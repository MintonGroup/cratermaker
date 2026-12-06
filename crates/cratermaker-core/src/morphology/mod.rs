//! Crater topographic profiles, morphometry scaling, H-field textures, central peaks,
//! ray systems, and mesh crater emplacement.

pub mod basicmoon;
pub mod central_peak;
pub mod form_crater;
pub mod morphometry;
pub mod realmoon;
pub mod realmoon_texture;

pub use crate::math::{
    blend_step, cosine_step, smooth_clamp, smooth_positive_part, smootherstep, smoothstep,
};
pub use crate::rng::standard_normal;

/// Generation-stamped O(1)-reset node and face reservation tracker for non-overlapping crater batching.
#[derive(Default, Debug)]
pub struct OverlapReservationTracker {
    node_stamps: Vec<u32>,
    face_stamps: Vec<u32>,
    generation: u32,
}

impl OverlapReservationTracker {
    /// Construct an empty [`OverlapReservationTracker`].
    pub fn new() -> Self {
        Self::default()
    }

    /// Begin a new non-overlapping batch pass in O(1) time without zeroing previous buffers.
    pub fn begin_batch(&mut self) {
        if self.generation == u32::MAX {
            self.node_stamps.fill(0);
            self.face_stamps.fill(0);
            self.generation = 1;
        } else {
            self.generation += 1;
        }
    }

    /// Return `true` and mark `nodes` and `faces` as reserved if none of them were already reserved
    /// in the current batch; return `false` without mutating stamps if any index collides.
    pub fn try_reserve(&mut self, nodes: &[i64], faces: &[i64]) -> bool {
        let stamp = self.generation;
        for &n in nodes {
            if n >= 0 {
                let u = n as usize;
                if u < self.node_stamps.len() && self.node_stamps[u] == stamp {
                    return false;
                }
            }
        }
        for &f in faces {
            if f >= 0 {
                let u = f as usize;
                if u < self.face_stamps.len() && self.face_stamps[u] == stamp {
                    return false;
                }
            }
        }
        if let Some(&max_n) = nodes.iter().max()
            && max_n >= 0
        {
            let needed = max_n as usize + 1;
            if needed > self.node_stamps.len() {
                self.node_stamps
                    .resize(needed.max(self.node_stamps.len() * 2), 0);
            }
        }
        if let Some(&max_f) = faces.iter().max()
            && max_f >= 0
        {
            let needed = max_f as usize + 1;
            if needed > self.face_stamps.len() {
                self.face_stamps
                    .resize(needed.max(self.face_stamps.len() * 2), 0);
            }
        }
        for &n in nodes {
            if n >= 0 {
                self.node_stamps[n as usize] = stamp;
            }
        }
        for &f in faces {
            if f >= 0 {
                self.face_stamps[f as usize] = stamp;
            }
        }
        true
    }
}
