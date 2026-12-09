//! Shared persistence, atomic JSON manifest I/O, time-variable lookup, and byte-shuffle XOR helpers
//! used across Cratermaker's Zarr (`SurfaceStore`) and Parquet (`CountingStore`) storage backends.

use crate::{CratermakerError, Result};
use rayon::prelude::*;
use serde::Serialize;
use serde::de::DeserializeOwned;
use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

/// Default number of intervals grouped into each keyframe shard in Zarr (`SurfaceStore`)
/// and Parquet (`CountingStore`) persistence backends.
pub const DEFAULT_SHARD_SIZE: usize = 50;

/// Default Zstandard compression level used across Zarr and Parquet storage backends.
pub const DEFAULT_ZSTD_LEVEL: i32 = 3;

/// Atomically serialize `value` to `root_dir/filename` via a sibling `.tmp` file + rename.
pub(crate) fn write_json_atomic<T: Serialize>(
    root_dir: &Path,
    filename: &str,
    value: &T,
) -> Result<()> {
    let target = root_dir.join(filename);
    let tmp = root_dir.join(format!(".{filename}.tmp"));
    let json = serde_json::to_string_pretty(value).map_err(|e| {
        CratermakerError::Storage(format!("Manifest serialize error ({filename}): {e}"))
    })?;
    fs::write(&tmp, json).map_err(|e| {
        CratermakerError::Storage(format!("Failed to write temp manifest ({filename}): {e}"))
    })?;
    fs::rename(&tmp, &target).map_err(|e| {
        CratermakerError::Storage(format!("Failed to rename manifest ({filename}): {e}"))
    })?;
    Ok(())
}

/// Read and deserialize `root_dir/filename` if it exists on disk, returning `Ok(None)` when absent.
pub(crate) fn read_json_if_exists<T: DeserializeOwned>(
    root_dir: &Path,
    filename: &str,
) -> Result<Option<T>> {
    let path = root_dir.join(filename);
    if !path.exists() {
        return Ok(None);
    }
    let txt = fs::read_to_string(&path).map_err(|e| {
        CratermakerError::Storage(format!("Failed to read manifest ({filename}): {e}"))
    })?;
    let parsed = serde_json::from_str(&txt).map_err(|e| {
        CratermakerError::Storage(format!("Failed to parse manifest ({filename}): {e}"))
    })?;
    Ok(Some(parsed))
}

/// Filter a store's `time_variables` map to an optional single `interval`.
pub(crate) fn query_time_variables(
    all: &BTreeMap<i64, BTreeMap<String, f64>>,
    interval: Option<i64>,
) -> BTreeMap<i64, BTreeMap<String, f64>> {
    match interval {
        Some(iv) => {
            let mut m = BTreeMap::new();
            if let Some(tv) = all.get(&iv) {
                m.insert(iv, tv.clone());
            }
            m
        }
        None => all.clone(),
    }
}

/// Recursively compute total file bytes inside `dir`.
pub(crate) fn dir_disk_bytes(dir: &Path) -> u64 {
    let mut total = 0u64;
    if let Ok(entries) = fs::read_dir(dir) {
        for entry in entries.flatten() {
            let p = entry.path();
            if p.is_dir() {
                total += dir_disk_bytes(&p);
            } else if let Ok(meta) = p.metadata() {
                total += meta.len();
            }
        }
    }
    total
}

/// Byte-shuffle: transpose `[n_elems, itemsize]` -> `[itemsize, n_elems]` in parallel.
#[allow(dead_code)]
pub(crate) fn byte_shuffle(bytes: &[u8], itemsize: usize) -> Vec<u8> {
    if itemsize <= 1 || bytes.is_empty() {
        return bytes.to_vec();
    }
    let n = bytes.len() / itemsize;
    let mut out = vec![0u8; bytes.len()];
    out.par_chunks_exact_mut(n)
        .enumerate()
        .for_each(|(b, plane)| {
            for i in 0..n {
                plane[i] = bytes[i * itemsize + b];
            }
        });
    out
}

/// Inverse byte-shuffle + XOR directly into `target` in parallel.
pub(crate) fn byte_unshuffle_xor_inplace(target: &mut [u8], shuffled_xor: &[u8], itemsize: usize) {
    if target.is_empty() {
        return;
    }
    if itemsize <= 1 {
        target
            .par_iter_mut()
            .zip(shuffled_xor.par_iter())
            .for_each(|(t, &x)| *t ^= x);
        return;
    }
    let n = target.len() / itemsize;
    target
        .par_chunks_exact_mut(itemsize)
        .enumerate()
        .for_each(|(i, dst)| {
            for b in 0..itemsize {
                dst[b] ^= shuffled_xor[b * n + i];
            }
        });
}

/// Apply sparse XOR `(indices, xor_bytes)` directly into `target`.
pub(crate) fn apply_sparse_xor_inplace(
    target: &mut [u8],
    indices: &[u32],
    xor_bytes: &[u8],
    itemsize: usize,
) {
    for (k, &idx) in indices.iter().enumerate() {
        let off = (idx as usize) * itemsize;
        let xoff = k * itemsize;
        for b in 0..itemsize {
            target[off + b] ^= xor_bytes[xoff + b];
        }
    }
}
