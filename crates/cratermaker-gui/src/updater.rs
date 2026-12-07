//! Pure-Rust desktop application update checker and verified installer launcher (`Option 1`).
//!
//! Fetches `release-manifest.json` from GitHub Releases in a background thread, compares
//! Cratermaker CalVer/pre-release versions, persists user update-check preferences, streams
//! platform installers with incremental SHA-256 verification on macOS (`.pkg`) and Windows
//! (`.msi`), and surfaces native package-manager upgrade instructions on Linux (`.deb` / `.rpm`).

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::mpsc::{self, Receiver};
use std::thread;
use std::time::Duration;

/// Default URL of the release manifest published on GitHub Releases.
pub const DEFAULT_MANIFEST_URL: &str =
    "https://github.com/MintonGroup/cratermaker/releases/latest/download/release-manifest.json";

/// Fallback web downloads page URL when a manifest omits `downloads_page_url`.
pub const DEFAULT_DOWNLOADS_URL: &str =
    "https://cratermaker.readthedocs.io/en/latest/download.html";

/// Fallback GitHub Releases page URL.
pub const DEFAULT_RELEASES_URL: &str = "https://github.com/MintonGroup/cratermaker/releases/latest";

const STARTUP_CHECK_DELAY: Duration = Duration::from_secs(2);
const HTTP_TIMEOUT: Duration = Duration::from_secs(10);
const DOWNLOAD_TIMEOUT: Duration = Duration::from_secs(300);
const DOWNLOAD_CHUNK_BYTES: usize = 64 * 1024;

/// Single downloadable installer entry inside `release-manifest.json`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReleaseAsset {
    /// Installer filename (e.g. `Cratermaker-macos-arm64.pkg`).
    pub filename: String,
    /// Direct HTTPS download URL.
    pub url: String,
    /// Expected lowercase hexadecimal SHA-256 digest of the installer file.
    pub sha256: String,
}

/// Top-level `release-manifest.json` payload attached to each GitHub Release.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReleaseManifest {
    /// Release version string (e.g. `"2026.12.0"`).
    pub version: String,
    /// Optional ISO-8601 publication timestamp.
    #[serde(default)]
    pub published_at: String,
    /// URL to human-readable release notes.
    #[serde(default)]
    pub release_notes_url: String,
    /// URL to the explicit multi-platform documentation downloads page.
    #[serde(default)]
    pub downloads_page_url: String,
    /// Platform key (`"macos-aarch64"`, `"windows-x86_64"`, `"linux-deb-x86_64"`, ...) -> asset.
    #[serde(default)]
    pub assets: BTreeMap<String, ReleaseAsset>,
}

impl ReleaseManifest {
    /// Effective release-notes URL with fallback to GitHub Releases.
    pub fn notes_url(&self) -> &str {
        if self.release_notes_url.trim().is_empty() {
            DEFAULT_RELEASES_URL
        } else {
            self.release_notes_url.as_str()
        }
    }

    /// Effective documentation downloads page URL with fallback.
    pub fn downloads_url(&self) -> &str {
        if self.downloads_page_url.trim().is_empty() {
            DEFAULT_DOWNLOADS_URL
        } else {
            self.downloads_page_url.as_str()
        }
    }
}

/// Packaging channel under which this `cratermaker-gui` binary was built.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PackageChannel {
    /// macOS `.pkg` installer bundle (`/Applications/Cratermaker.app`).
    MacPkg,
    /// Windows `.msi` installer package.
    WindowsMsi,
    /// Debian / Ubuntu `.deb` system package.
    LinuxDeb,
    /// RHEL / Rocky / Fedora `.rpm` system package.
    LinuxRpm,
    /// `cratermaker-gui` wheel installed with pip (usually through `cratermaker[gui]`).
    PythonWheel,
    /// Local developer / `cargo build` source build.
    SourceBuild,
}

impl PackageChannel {
    /// Detect the active packaging channel from compile-time `CRATERMAKER_PACKAGE_FORMAT` or target OS.
    pub fn detect() -> Self {
        match option_env!("CRATERMAKER_PACKAGE_FORMAT") {
            Some(fmt) if fmt.eq_ignore_ascii_case("pkg") => Self::MacPkg,
            Some(fmt) if fmt.eq_ignore_ascii_case("msi") => Self::WindowsMsi,
            Some(fmt) if fmt.eq_ignore_ascii_case("deb") => Self::LinuxDeb,
            Some(fmt) if fmt.eq_ignore_ascii_case("rpm") => Self::LinuxRpm,
            Some(fmt) if fmt.eq_ignore_ascii_case("wheel") => Self::PythonWheel,
            Some(fmt) if fmt.eq_ignore_ascii_case("source") => Self::SourceBuild,
            _ => {
                if env!("CARGO_PKG_VERSION") == "0.0.0" {
                    Self::SourceBuild
                } else {
                    match std::env::consts::OS {
                        "macos" => Self::MacPkg,
                        "windows" => Self::WindowsMsi,
                        _ => Self::SourceBuild,
                    }
                }
            }
        }
    }

    /// Return the `release-manifest.json` asset key matching `(channel, os, arch)`.
    pub fn asset_key_for(self, os: &str, arch: &str) -> Option<&'static str> {
        match (self, os, arch) {
            (Self::MacPkg | Self::SourceBuild, "macos", "aarch64") => Some("macos-aarch64"),
            (Self::WindowsMsi | Self::SourceBuild, "windows", "x86_64") => Some("windows-x86_64"),
            (Self::LinuxDeb, "linux", "x86_64") => Some("linux-deb-x86_64"),
            (Self::LinuxDeb, "linux", "aarch64") => Some("linux-deb-aarch64"),
            (Self::LinuxRpm, "linux", "x86_64") => Some("linux-rpm-x86_64"),
            (Self::LinuxRpm, "linux", "aarch64") => Some("linux-rpm-aarch64"),
            _ => None,
        }
    }

    /// Whether this installation supports downloading and launching a standalone OS installer directly.
    pub fn supports_direct_installer(self) -> bool {
        matches!(self, Self::MacPkg | Self::WindowsMsi)
    }

    /// Suggested terminal command for upgrading package-manager or source installations.
    pub fn upgrade_hint(self, asset: Option<&ReleaseAsset>) -> String {
        let fname = asset
            .map(|a| a.filename.as_str())
            .unwrap_or("<package-file>");
        match self {
            Self::LinuxDeb => format!("sudo apt install ./{fname}"),
            Self::LinuxRpm => format!("sudo dnf upgrade ./{fname}"),
            Self::PythonWheel => "python -m pip install --upgrade \"cratermaker[gui]\"".to_string(),
            Self::SourceBuild => "git pull && cargo build --release -p cratermaker-gui".to_string(),
            Self::MacPkg | Self::WindowsMsi => String::new(),
        }
    }
}

/// Persisted user preferences for startup update checks.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct UpdaterPrefs {
    /// Automatically check GitHub Releases for updates at GUI startup.
    #[serde(default = "default_true")]
    pub check_updates_on_startup: bool,
    /// Optional version string dismissed via "Skip This Version".
    #[serde(default)]
    pub dismissed_version: Option<String>,
}

fn default_true() -> bool {
    true
}

impl Default for UpdaterPrefs {
    fn default() -> Self {
        Self {
            check_updates_on_startup: true,
            dismissed_version: None,
        }
    }
}

impl UpdaterPrefs {
    /// Default OS-standard configuration file path for Cratermaker GUI preferences.
    pub fn default_path() -> Option<PathBuf> {
        #[cfg(target_os = "macos")]
        {
            let home = std::env::var_os("HOME")?;
            Some(
                PathBuf::from(home)
                    .join("Library")
                    .join("Application Support")
                    .join("org.mintongroup.cratermaker")
                    .join("updater.json"),
            )
        }
        #[cfg(target_os = "windows")]
        {
            let appdata = std::env::var_os("APPDATA")?;
            Some(
                PathBuf::from(appdata)
                    .join("Cratermaker")
                    .join("updater.json"),
            )
        }
        #[cfg(not(any(target_os = "macos", target_os = "windows")))]
        {
            if let Some(xdg) = std::env::var_os("XDG_CONFIG_HOME") {
                return Some(PathBuf::from(xdg).join("cratermaker").join("updater.json"));
            }
            let home = std::env::var_os("HOME")?;
            Some(
                PathBuf::from(home)
                    .join(".config")
                    .join("cratermaker")
                    .join("updater.json"),
            )
        }
    }

    /// Load preferences from disk, returning [`Self::default`] if missing or unreadable.
    pub fn load() -> Self {
        Self::default_path()
            .and_then(|p| Self::load_from(&p).ok())
            .unwrap_or_default()
    }

    /// Load preferences from an explicit path.
    pub fn load_from(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
        serde_json::from_str(&text).map_err(|e| e.to_string())
    }

    /// Persist preferences to the default OS configuration path.
    pub fn save(&self) -> Result<(), String> {
        let Some(path) = Self::default_path() else {
            return Ok(());
        };
        self.save_to(&path)
    }

    /// Persist preferences atomically to `path`.
    pub fn save_to(&self, path: &Path) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        let json = serde_json::to_string_pretty(self).map_err(|e| e.to_string())?;
        let tmp = path.with_extension("json.tmp");
        fs::write(&tmp, json).map_err(|e| e.to_string())?;
        fs::rename(&tmp, path).map_err(|e| e.to_string())
    }
}

/// Parsed representation of a Cratermaker CalVer / SemVer / PEP 440 version string.
#[derive(Clone, Debug, PartialEq, Eq)]
struct ParsedVersion {
    numbers: Vec<u64>,
    /// `-3` = dev, `-2` = alpha, `-1` = beta, `0` = rc, `1` = final release.
    pre_stage: i8,
    pre_num: u64,
}

impl ParsedVersion {
    fn parse(raw: &str) -> Option<Self> {
        let trimmed = raw.trim().trim_start_matches(['v', 'V']);
        if trimmed.is_empty() {
            return None;
        }
        // Strip `+g2c054571` local git metadata
        let core_and_pre = trimmed.split('+').next().unwrap_or(trimmed);
        // Normalize separators `-` and `~`
        let normalized = core_and_pre.replace(['-', '~'], ".");
        let mut numbers = Vec::new();
        let mut pre_stage: i8 = 1;
        let mut pre_num: u64 = 0;

        for token in normalized.split('.') {
            if token.is_empty() {
                continue;
            }
            if let Ok(n) = token.parse::<u64>() {
                if pre_stage == 1 {
                    numbers.push(n);
                } else {
                    pre_num = n;
                }
                continue;
            }
            // Split leading digits, stage letters, and trailing digits (e.g. `0a0` or `a94`)
            let lead_end = token
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(token.len());
            if lead_end > 0
                && pre_stage == 1
                && let Ok(n) = token[..lead_end].parse::<u64>()
            {
                numbers.push(n);
            }
            let rest = &token[lead_end..];
            let alpha_end = rest
                .find(|c: char| c.is_ascii_digit())
                .unwrap_or(rest.len());
            let tag = rest[..alpha_end].to_ascii_lowercase();
            let trail = &rest[alpha_end..];
            pre_stage = match tag.as_str() {
                "dev" => -3,
                "a" | "alpha" => -2,
                "b" | "beta" => -1,
                "rc" | "c" | "pre" => 0,
                _ => return None,
            };
            if let Ok(n) = trail.parse::<u64>() {
                pre_num = n;
            }
        }

        if numbers.is_empty() {
            return None;
        }
        while numbers.len() > 1 && numbers.last() == Some(&0) {
            numbers.pop();
        }
        Some(Self {
            numbers,
            pre_stage,
            pre_num,
        })
    }
}

/// Compare two Cratermaker CalVer / PEP 440 / SemVer version strings (`"2026.12.0a0"` < `"2026.12.0"`).
pub fn compare_versions(a: &str, b: &str) -> Ordering {
    match (ParsedVersion::parse(a), ParsedVersion::parse(b)) {
        (Some(va), Some(vb)) => {
            let max_len = va.numbers.len().max(vb.numbers.len());
            for i in 0..max_len {
                let na = va.numbers.get(i).copied().unwrap_or(0);
                let nb = vb.numbers.get(i).copied().unwrap_or(0);
                match na.cmp(&nb) {
                    Ordering::Equal => continue,
                    non_eq => return non_eq,
                }
            }
            va.pre_stage
                .cmp(&vb.pre_stage)
                .then_with(|| va.pre_num.cmp(&vb.pre_num))
        }
        _ => a.trim().cmp(b.trim()),
    }
}

/// Compute the lowercase hex SHA-256 digest of a byte slice.
pub fn sha256_hex(bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    format!("{:x}", hasher.finalize())
}

/// Verify that `actual_hex` matches `expected_hex` (case-insensitive, ignoring surrounding whitespace).
pub fn verify_sha256_digest(actual_hex: &str, expected_hex: &str) -> Result<(), String> {
    let actual = actual_hex.trim().to_ascii_lowercase();
    let expected = expected_hex.trim().to_ascii_lowercase();
    if expected.len() != 64 || !expected.chars().all(|c| c.is_ascii_hexdigit()) {
        return Err("Manifest SHA-256 digest is missing or malformed".into());
    }
    if actual != expected {
        return Err(format!(
            "SHA-256 checksum mismatch (expected {expected}, got {actual})"
        ));
    }
    Ok(())
}

/// Events sent from background update-check or download threads to the GUI thread.
#[derive(Clone, Debug)]
pub enum UpdaterEvent {
    /// Manifest fetched successfully.
    ManifestFetched(ReleaseManifest),
    /// Check failed (network offline, HTTP error, or JSON parse error).
    CheckFailed(String),
    /// Fractional download progress in `0.0..=1.0`.
    DownloadProgress(f32),
    /// Installer downloaded and SHA-256 verified at the given local path.
    InstallerVerified(PathBuf),
    /// Download or SHA-256 verification failed.
    DownloadFailed(String),
}

/// High-level state of the updater UI.
#[derive(Clone, Debug, Default)]
pub enum DownloadState {
    /// Not currently downloading an installer.
    #[default]
    Idle,
    /// Streaming installer (`0.0..=1.0`).
    Downloading(f32),
    /// Downloaded and SHA-256 verified at path, ready to launch.
    Verified(PathBuf),
    /// Error message from the most recent check or download attempt.
    Failed(String),
}

/// Stateful controller managing update checks, preferences, and verified installer downloads.
pub struct UpdaterController {
    /// Compiled version of this `cratermaker-gui` binary.
    pub current_version: String,
    /// Detected packaging channel (`MacPkg`, `WindowsMsi`, `LinuxDeb`, `LinuxRpm`, `PythonWheel`, `SourceBuild`).
    pub channel: PackageChannel,
    /// User update preferences.
    pub prefs: UpdaterPrefs,
    /// Manifest discovered when a newer release exists (`manifest.version > current_version`).
    pub available_update: Option<ReleaseManifest>,
    /// True when the most recent manual check confirmed the app is already up to date.
    pub confirmed_up_to_date: bool,
    /// True while a background manifest check is running.
    pub checking: bool,
    /// State of any installer download / verification.
    pub download: DownloadState,
    rx: Option<Receiver<UpdaterEvent>>,
    last_check_was_manual: bool,
}

impl UpdaterController {
    /// Initialize controller and optionally kick off a non-blocking startup check.
    pub fn new(enable_startup_check: bool) -> Self {
        let current_version = env!("CARGO_PKG_VERSION").to_string();
        let channel = PackageChannel::detect();
        let prefs = UpdaterPrefs::load();
        let mut ctrl = Self {
            current_version,
            channel,
            prefs,
            available_update: None,
            confirmed_up_to_date: false,
            checking: false,
            download: DownloadState::Idle,
            rx: None,
            last_check_was_manual: false,
        };

        let custom_url_set = std::env::var_os("CRATERMAKER_UPDATE_MANIFEST_URL").is_some();
        let should_auto_check = enable_startup_check
            && ctrl.prefs.check_updates_on_startup
            && (ctrl.current_version != "0.0.0" || custom_url_set);
        if should_auto_check {
            ctrl.start_check(false);
        }
        ctrl
    }

    /// True while a background check or installer download thread is active.
    pub fn is_busy(&self) -> bool {
        self.rx.is_some()
    }

    /// Return the newer release version string if an undismissed update is available for the header badge.
    pub fn badge_version(&self) -> Option<&str> {
        let manifest = self.available_update.as_ref()?;
        if self.prefs.dismissed_version.as_deref() == Some(manifest.version.as_str()) {
            return None;
        }
        Some(manifest.version.as_str())
    }

    /// Return the platform-matched installer asset from `available_update`, if present.
    pub fn matched_asset(&self) -> Option<&ReleaseAsset> {
        let manifest = self.available_update.as_ref()?;
        let key = self
            .channel
            .asset_key_for(std::env::consts::OS, std::env::consts::ARCH)?;
        manifest.assets.get(key)
    }

    /// Start a background update check (`manual = true` surfaces errors and clears dismissed filter in dialog).
    pub fn start_check(&mut self, manual: bool) {
        if self.is_busy() {
            return;
        }
        let url = std::env::var("CRATERMAKER_UPDATE_MANIFEST_URL")
            .unwrap_or_else(|_| DEFAULT_MANIFEST_URL.to_string());
        let delay = if manual {
            Duration::ZERO
        } else {
            STARTUP_CHECK_DELAY
        };
        let (tx, rx) = mpsc::channel();
        self.checking = true;
        self.confirmed_up_to_date = false;
        if manual {
            self.download = DownloadState::Idle;
        }
        self.last_check_was_manual = manual;
        self.rx = Some(rx);

        thread::spawn(move || {
            if !delay.is_zero() {
                thread::sleep(delay);
            }
            match fetch_manifest(&url) {
                Ok(manifest) => {
                    let _ = tx.send(UpdaterEvent::ManifestFetched(manifest));
                }
                Err(err) => {
                    let _ = tx.send(UpdaterEvent::CheckFailed(err));
                }
            }
        });
    }

    /// Start streaming and SHA-256 verifying the matched platform installer in the background.
    pub fn start_download(&mut self) {
        if self.is_busy() {
            return;
        }
        let Some(asset) = self.matched_asset().cloned() else {
            self.download =
                DownloadState::Failed("No installer asset found for this platform.".into());
            return;
        };
        let (tx, rx) = mpsc::channel();
        self.download = DownloadState::Downloading(0.0);
        self.rx = Some(rx);

        thread::spawn(move || match download_and_verify_asset(&asset, &tx) {
            Ok(path) => {
                let _ = tx.send(UpdaterEvent::InstallerVerified(path));
            }
            Err(err) => {
                let _ = tx.send(UpdaterEvent::DownloadFailed(err));
            }
        });
    }

    /// Poll pending events from the background worker without blocking.
    pub fn poll(&mut self) {
        let mut disconnect = false;
        let mut events = Vec::new();
        if let Some(ref rx) = self.rx {
            loop {
                match rx.try_recv() {
                    Ok(ev) => events.push(ev),
                    Err(mpsc::TryRecvError::Empty) => break,
                    Err(mpsc::TryRecvError::Disconnected) => {
                        disconnect = true;
                        break;
                    }
                }
            }
        }
        for ev in events {
            match ev {
                UpdaterEvent::ManifestFetched(manifest) => {
                    self.checking = false;
                    disconnect = true;
                    let is_newer = self.current_version == "0.0.0"
                        && std::env::var_os("CRATERMAKER_UPDATE_MANIFEST_URL").is_some()
                        || (self.current_version != "0.0.0"
                            && compare_versions(&manifest.version, &self.current_version)
                                == Ordering::Greater);
                    if is_newer {
                        self.available_update = Some(manifest);
                        self.confirmed_up_to_date = false;
                    } else {
                        self.available_update = None;
                        self.confirmed_up_to_date = true;
                    }
                }
                UpdaterEvent::CheckFailed(err) => {
                    self.checking = false;
                    disconnect = true;
                    if self.last_check_was_manual {
                        self.download =
                            DownloadState::Failed(format!("Update check failed: {err}"));
                    }
                }
                UpdaterEvent::DownloadProgress(frac) => {
                    self.download = DownloadState::Downloading(frac.clamp(0.0, 1.0));
                }
                UpdaterEvent::InstallerVerified(path) => {
                    self.download = DownloadState::Verified(path);
                    disconnect = true;
                }
                UpdaterEvent::DownloadFailed(err) => {
                    self.download = DownloadState::Failed(err);
                    disconnect = true;
                }
            }
        }
        if disconnect {
            self.rx = None;
            self.checking = false;
        }
    }

    /// Update the startup auto-check preference and persist to disk.
    pub fn set_auto_check(&mut self, enabled: bool) {
        self.prefs.check_updates_on_startup = enabled;
        let _ = self.prefs.save();
    }

    /// Mark the currently advertised update version as skipped/dismissed.
    pub fn dismiss_current_update(&mut self) {
        if let Some(ref m) = self.available_update {
            self.prefs.dismissed_version = Some(m.version.clone());
            let _ = self.prefs.save();
        }
    }
}

fn fetch_manifest(url: &str) -> Result<ReleaseManifest, String> {
    if let Some(local_path) = url.strip_prefix("file://") {
        let text = fs::read_to_string(local_path).map_err(|e| e.to_string())?;
        return serde_json::from_str(&text).map_err(|e| e.to_string());
    }
    let config = ureq::Agent::config_builder()
        .timeout_global(Some(HTTP_TIMEOUT))
        .user_agent(format!("cratermaker-gui/{}", env!("CARGO_PKG_VERSION")))
        .build();
    let agent: ureq::Agent = config.into();
    let mut resp = agent.get(url).call().map_err(|e| e.to_string())?;
    let body = resp
        .body_mut()
        .read_to_string()
        .map_err(|e| e.to_string())?;
    serde_json::from_str(&body).map_err(|e| e.to_string())
}

fn sanitize_filename(name: &str) -> String {
    let base = Path::new(name)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("cratermaker-installer");
    base.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '.' | '-' | '_') {
                c
            } else {
                '_'
            }
        })
        .collect()
}

fn download_and_verify_asset(
    asset: &ReleaseAsset,
    tx: &mpsc::Sender<UpdaterEvent>,
) -> Result<PathBuf, String> {
    let safe_name = sanitize_filename(&asset.filename);
    let dest_dir = std::env::temp_dir().join(format!("cratermaker-update-{}", std::process::id()));
    fs::create_dir_all(&dest_dir).map_err(|e| e.to_string())?;
    let dest_path = dest_dir.join(&safe_name);
    let part_path = dest_dir.join(format!("{safe_name}.part"));

    let mut hasher = Sha256::new();

    if let Some(local_src) = asset.url.strip_prefix("file://") {
        let bytes = fs::read(local_src).map_err(|e| e.to_string())?;
        hasher.update(&bytes);
        let actual = format!("{:x}", hasher.finalize());
        verify_sha256_digest(&actual, &asset.sha256)?;
        fs::write(&dest_path, &bytes).map_err(|e| e.to_string())?;
        let _ = tx.send(UpdaterEvent::DownloadProgress(1.0));
        return Ok(dest_path);
    }

    let config = ureq::Agent::config_builder()
        .timeout_global(Some(DOWNLOAD_TIMEOUT))
        .user_agent(format!("cratermaker-gui/{}", env!("CARGO_PKG_VERSION")))
        .build();
    let agent: ureq::Agent = config.into();
    let mut resp = agent.get(&asset.url).call().map_err(|e| e.to_string())?;
    let total_len: Option<u64> = resp
        .headers()
        .get("content-length")
        .and_then(|v| v.to_str().ok())
        .and_then(|s| s.parse::<u64>().ok())
        .filter(|&n| n > 0);

    let mut reader = resp.body_mut().as_reader();
    let file = File::create(&part_path).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::new(file);
    let mut buf = vec![0u8; DOWNLOAD_CHUNK_BYTES];
    let mut downloaded: u64 = 0;

    loop {
        let n = reader.read(&mut buf).map_err(|e| {
            let _ = fs::remove_file(&part_path);
            e.to_string()
        })?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
        writer.write_all(&buf[..n]).map_err(|e| {
            let _ = fs::remove_file(&part_path);
            e.to_string()
        })?;
        downloaded += n as u64;
        if let Some(total) = total_len {
            let _ = tx.send(UpdaterEvent::DownloadProgress(
                (downloaded as f32 / total as f32).clamp(0.0, 0.99),
            ));
        }
    }
    writer.flush().map_err(|e| e.to_string())?;
    drop(writer);

    let actual_hex = format!("{:x}", hasher.finalize());
    if let Err(err) = verify_sha256_digest(&actual_hex, &asset.sha256) {
        let _ = fs::remove_file(&part_path);
        return Err(err);
    }
    fs::rename(&part_path, &dest_path).map_err(|e| e.to_string())?;
    let _ = tx.send(UpdaterEvent::DownloadProgress(1.0));
    Ok(dest_path)
}

/// Launch a verified native OS installer package (`.pkg` on macOS, `.msi` on Windows).
pub fn launch_installer(installer_path: &Path) -> Result<(), String> {
    if !installer_path.is_file() {
        return Err(format!(
            "Verified installer file not found: {}",
            installer_path.display()
        ));
    }
    #[cfg(target_os = "macos")]
    {
        Command::new("open")
            .arg(installer_path)
            .spawn()
            .map_err(|e| format!("Failed to open macOS installer: {e}"))?;
        Ok(())
    }
    #[cfg(target_os = "windows")]
    {
        Command::new("msiexec")
            .arg("/i")
            .arg(installer_path)
            .spawn()
            .map_err(|e| format!("Failed to launch Windows MSI installer: {e}"))?;
        Ok(())
    }
    #[cfg(not(any(target_os = "macos", target_os = "windows")))]
    {
        Err(format!(
            "Direct installer launch is not supported on this platform; install '{}' with your system package manager.",
            installer_path.display()
        ))
    }
}

/// Open an `https://` URL in the user's default system web browser.
pub fn open_external_url(url: &str) -> Result<(), String> {
    if !(url.starts_with("https://") || url.starts_with("http://")) {
        return Err("Refusing to open non-HTTP(S) URL".into());
    }
    #[cfg(target_os = "macos")]
    {
        Command::new("open")
            .arg(url)
            .spawn()
            .map_err(|e| e.to_string())?;
        Ok(())
    }
    #[cfg(target_os = "windows")]
    {
        Command::new("rundll32")
            .args(["url.dll,FileProtocolHandler", url])
            .spawn()
            .map_err(|e| e.to_string())?;
        Ok(())
    }
    #[cfg(not(any(target_os = "macos", target_os = "windows")))]
    {
        Command::new("xdg-open")
            .arg(url)
            .spawn()
            .map_err(|e| e.to_string())?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calver_ordering_handles_prereleases_and_git_describe() {
        assert_eq!(
            compare_versions("2026.11.0a0", "2026.12.0a0"),
            Ordering::Less
        );
        assert_eq!(compare_versions("2026.12.0a0", "2026.12.0"), Ordering::Less);
        assert_eq!(
            compare_versions("2026.12.0~a0", "2026.12.0"),
            Ordering::Less
        );
        assert_eq!(
            compare_versions("2026.12.0-a94+g2c054571", "2026.12.0"),
            Ordering::Less
        );
        assert_eq!(
            compare_versions("v2026.12.0", "2026.12.0.0"),
            Ordering::Equal
        );
        assert_eq!(
            compare_versions("2026.12.1", "2026.12.0"),
            Ordering::Greater
        );
        assert_eq!(
            compare_versions("2026.12.0rc1", "2026.12.0b2"),
            Ordering::Greater
        );
    }

    #[test]
    fn manifest_deserialization_and_platform_selection() {
        let sample = r#"{
            "version": "2026.12.0",
            "published_at": "2026-12-06T21:00:00Z",
            "release_notes_url": "https://github.com/MintonGroup/cratermaker/releases/tag/v2026.12.0",
            "downloads_page_url": "https://cratermaker.readthedocs.io/en/latest/download.html",
            "assets": {
                "macos-aarch64": {
                    "filename": "Cratermaker-macos-arm64.pkg",
                    "url": "https://example.com/Cratermaker-macos-arm64.pkg",
                    "sha256": "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef"
                },
                "linux-deb-aarch64": {
                    "filename": "cratermaker_arm64.deb",
                    "url": "https://example.com/cratermaker_arm64.deb",
                    "sha256": "fedcba9876543210fedcba9876543210fedcba9876543210fedcba9876543210"
                }
            }
        }"#;
        let m: ReleaseManifest = serde_json::from_str(sample).unwrap();
        assert_eq!(m.version, "2026.12.0");
        assert_eq!(
            PackageChannel::MacPkg.asset_key_for("macos", "aarch64"),
            Some("macos-aarch64")
        );
        assert_eq!(
            PackageChannel::LinuxDeb.asset_key_for("linux", "aarch64"),
            Some("linux-deb-aarch64")
        );
        assert_eq!(
            PackageChannel::LinuxRpm.asset_key_for("linux", "x86_64"),
            Some("linux-rpm-x86_64")
        );
        assert!(PackageChannel::MacPkg.supports_direct_installer());
        assert!(!PackageChannel::LinuxDeb.supports_direct_installer());
        // A pip-installed GUI is upgraded with pip, never by downloading an OS installer.
        assert_eq!(
            PackageChannel::PythonWheel.asset_key_for("macos", "aarch64"),
            None
        );
        assert!(!PackageChannel::PythonWheel.supports_direct_installer());
        assert!(
            PackageChannel::PythonWheel
                .upgrade_hint(None)
                .contains("pip install --upgrade")
        );
    }

    #[test]
    fn sha256_verification_accepts_valid_and_rejects_tampered_payload() {
        let payload = b"cratermaker-installer-binary-test";
        let digest = sha256_hex(payload);
        assert!(verify_sha256_digest(&digest, &digest.to_ascii_uppercase()).is_ok());
        let tampered = sha256_hex(b"tampered");
        assert!(verify_sha256_digest(&tampered, &digest).is_err());
        assert!(verify_sha256_digest(&digest, "not-a-sha256").is_err());

        // End-to-end local `file://` download + verification round-trip
        let tmp_dir = std::env::temp_dir().join(format!("cm_upd_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&tmp_dir);
        fs::create_dir_all(&tmp_dir).unwrap();
        let src_pkg = tmp_dir.join("Cratermaker-test.pkg");
        fs::write(&src_pkg, payload).unwrap();

        let asset = ReleaseAsset {
            filename: "Cratermaker-test.pkg".into(),
            url: format!("file://{}", src_pkg.display()),
            sha256: digest,
        };
        let (tx, _rx) = mpsc::channel();
        let verified_path = download_and_verify_asset(&asset, &tx).unwrap();
        assert_eq!(fs::read(&verified_path).unwrap(), payload);

        let bad_asset = ReleaseAsset {
            sha256: "0000000000000000000000000000000000000000000000000000000000000000".into(),
            ..asset
        };
        assert!(download_and_verify_asset(&bad_asset, &tx).is_err());

        let prefs_path = tmp_dir.join("updater.json");
        let prefs = UpdaterPrefs {
            check_updates_on_startup: false,
            dismissed_version: Some("2026.12.0".into()),
        };
        prefs.save_to(&prefs_path).unwrap();
        assert_eq!(UpdaterPrefs::load_from(&prefs_path).unwrap(), prefs);

        let _ = fs::remove_dir_all(&tmp_dir);
        let _ = fs::remove_file(&verified_path);
    }
}
