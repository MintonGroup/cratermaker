//! Runtime resource-bundle discovery for standalone desktop installations.
//!
//! Locates bundled data directories (`share/cratermaker`, `share/proj`, `share/gdal`, and
//! `share/certs/cacert.pem`) relative to `std::env::current_exe()` across macOS `.app` bundles,
//! Windows `.msi` directories, and Linux `.deb` / `.rpm` FHS installations, and points the hfield
//! model loader, GDAL and PROJ at them (see [`init_bundle_environment`]).
//! The wheel layout (`cratermaker_gui/bin/cratermaker-gui` + `cratermaker_gui/share`) is the same
//! shape as the Linux one: `<exe_dir>/../share`.

use std::path::{Path, PathBuf};

/// Resolved runtime paths inside a packaged Cratermaker desktop installation.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BundlePaths {
    /// Directory containing `hfield_model.nc` (`share/cratermaker`).
    pub cratermaker_data_dir: Option<PathBuf>,
    /// Directory containing `proj.db` (`share/proj`).
    pub proj_data_dir: Option<PathBuf>,
    /// Directory containing GDAL support tables (`share/gdal`).
    pub gdal_data_dir: Option<PathBuf>,
    /// Optional CA certificate bundle (`share/certs/cacert.pem` or `ssl/cert.pem`) for HTTPS `/vsicurl/`.
    pub ssl_cert_file: Option<PathBuf>,
}

/// Discover bundled runtime resource paths relative to an executable path `exe_path`.
///
/// Checks standard package layouts in priority order:
/// 1. macOS `.app` bundle: `<App>.app/Contents/MacOS/cratermaker-gui` -> `../Resources/share`
/// 2. Windows `.msi` / portable directory: `<InstallDir>\cratermaker-gui.exe` -> `./share`
/// 3. Linux `.deb` / `.rpm` FHS prefix: `/usr/bin/cratermaker-gui` -> `../share`
pub fn discover_bundle_paths(exe_path: &Path) -> BundlePaths {
    let Some(exe_dir) = exe_path.parent() else {
        return BundlePaths::default();
    };

    let mut share_roots = Vec::with_capacity(3);
    if let Some(contents_dir) = exe_dir.parent() {
        // macOS `Contents/Resources/share`
        share_roots.push(contents_dir.join("Resources").join("share"));
        // Windows / portable `<exe_dir>/share`
        share_roots.push(exe_dir.join("share"));
        // Linux FHS `<prefix>/share`
        share_roots.push(contents_dir.join("share"));
    } else {
        share_roots.push(exe_dir.join("share"));
    }

    let mut out = BundlePaths::default();
    for share in &share_roots {
        if out.cratermaker_data_dir.is_none() {
            let cm_dir = share.join("cratermaker");
            if cm_dir.join("hfield_model.nc").is_file() {
                out.cratermaker_data_dir = Some(cm_dir);
            }
        }
        if out.proj_data_dir.is_none() {
            let proj_dir = share.join("proj");
            if proj_dir.join("proj.db").is_file() {
                out.proj_data_dir = Some(proj_dir);
            }
        }
        if out.gdal_data_dir.is_none() {
            let gdal_dir = share.join("gdal");
            if gdal_dir.is_dir() {
                out.gdal_data_dir = Some(gdal_dir);
            }
        }
        if out.ssl_cert_file.is_none() {
            for rel in [
                share.join("certs").join("cacert.pem"),
                share.join("ssl").join("cert.pem"),
            ] {
                if rel.is_file() {
                    out.ssl_cert_file = Some(rel);
                    break;
                }
            }
        }
    }
    out
}

/// Point GDAL, PROJ and the hfield model loader at the bundled resource directories.
///
/// GDAL and PROJ are configured through their own APIs, not environment variables: on Windows the C
/// runtime's `getenv`, which they use, reads its own copy of the environment taken at startup and
/// never sees variables set later with `std::env::set_var`.
///
/// The bundled GDAL data directory and PROJ search path always take precedence over `GDAL_DATA` and
/// `PROJ_DATA`: those files must match the GDAL and PROJ versions linked into this executable, and
/// a value inherited from the user's environment usually belongs to another installation (conda,
/// Homebrew, a system GDAL). `CRATERMAKER_DATA_DIR` and `SSL_CERT_FILE` are only filled in when
/// unset, so a developer override or an organisation's own certificate bundle (e.g. behind a
/// TLS-inspecting proxy) keeps working. GDAL consults `GDAL_CURL_CA_BUNDLE` and `CURL_CA_BUNDLE`
/// before `SSL_CERT_FILE`, so a user's own setting of either also wins.
///
/// Must be called once at process startup in `main()` before spawning worker threads or opening
/// GDAL datasets.
pub fn init_bundle_environment() {
    let Ok(exe) = std::env::current_exe() else {
        return;
    };
    // dunce gives a plain `C:\...` path on Windows instead of the verbatim `\\?\C:\...` form, to
    // which GDAL cannot append file names (it joins them with `/`).
    let resolved = dunce::canonicalize(&exe).unwrap_or(exe);
    let paths = discover_bundle_paths(&resolved);

    if let Some(dir) = &paths.cratermaker_data_dir
        && std::env::var_os("CRATERMAKER_DATA_DIR").is_none()
    {
        // Read by cratermaker-core through `std::env`, so an environment variable works here.
        // SAFETY: Called once on the main thread at startup before any background threads are
        // started.
        unsafe { std::env::set_var("CRATERMAKER_DATA_DIR", dir) };
    }
    if let Some(dir) = &paths.gdal_data_dir {
        set_gdal_config("GDAL_DATA", dir);
    }
    if let Some(dir) = &paths.proj_data_dir {
        set_proj_search_path(dir);
    }
    if let Some(file) = &paths.ssl_cert_file
        && std::env::var_os("SSL_CERT_FILE").is_none()
    {
        set_gdal_config("SSL_CERT_FILE", file);
    }
}

/// Set a GDAL configuration option, which takes precedence over the environment variable of the
/// same name.
fn set_gdal_config(key: &str, path: &Path) {
    if let Err(e) = gdal::config::set_config_option(key, &path.to_string_lossy()) {
        eprintln!("[WARN] Could not set GDAL option {key}: {e}");
    }
}

/// Make `dir` PROJ's only resource directory, in place of `PROJ_DATA`.
fn set_proj_search_path(dir: &Path) {
    let Ok(dir) = std::ffi::CString::new(dir.to_string_lossy().into_owned()) else {
        return;
    };
    let paths = [dir.as_ptr(), std::ptr::null()];
    // SAFETY: a NULL-terminated array of valid NUL-terminated strings, which PROJ copies before
    // returning.
    unsafe { gdal_sys::OSRSetPROJSearchPaths(paths.as_ptr()) };
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn detects_macos_windows_and_linux_bundle_layouts() {
        let base = std::env::temp_dir().join(format!("cm_bundle_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&base);

        // 1. macOS `.app` layout
        let mac_app = base.join("Cratermaker.app").join("Contents");
        let mac_exe = mac_app.join("MacOS").join("cratermaker-gui");
        let mac_share = mac_app.join("Resources").join("share");
        fs::create_dir_all(mac_exe.parent().unwrap()).unwrap();
        fs::create_dir_all(mac_share.join("cratermaker")).unwrap();
        fs::create_dir_all(mac_share.join("proj")).unwrap();
        fs::create_dir_all(mac_share.join("gdal")).unwrap();
        fs::create_dir_all(mac_share.join("certs")).unwrap();
        fs::write(&mac_exe, b"").unwrap();
        fs::write(mac_share.join("cratermaker/hfield_model.nc"), b"nc").unwrap();
        fs::write(mac_share.join("proj/proj.db"), b"sqlite").unwrap();
        fs::write(mac_share.join("certs/cacert.pem"), b"pem").unwrap();

        let p_mac = discover_bundle_paths(&mac_exe);
        assert_eq!(
            p_mac.cratermaker_data_dir.as_deref(),
            Some(mac_share.join("cratermaker").as_path())
        );
        assert_eq!(
            p_mac.proj_data_dir.as_deref(),
            Some(mac_share.join("proj").as_path())
        );
        assert_eq!(
            p_mac.gdal_data_dir.as_deref(),
            Some(mac_share.join("gdal").as_path())
        );
        assert_eq!(
            p_mac.ssl_cert_file.as_deref(),
            Some(mac_share.join("certs/cacert.pem").as_path())
        );

        // 2. Windows layout (`<InstallDir>/cratermaker-gui.exe` + `<InstallDir>/share/...`)
        let win_dir = base.join("win_install");
        let win_exe = win_dir.join("cratermaker-gui.exe");
        let win_share = win_dir.join("share");
        fs::create_dir_all(win_share.join("cratermaker")).unwrap();
        fs::create_dir_all(win_share.join("proj")).unwrap();
        fs::write(&win_exe, b"").unwrap();
        fs::write(win_share.join("cratermaker/hfield_model.nc"), b"nc").unwrap();
        fs::write(win_share.join("proj/proj.db"), b"sqlite").unwrap();

        let p_win = discover_bundle_paths(&win_exe);
        assert_eq!(
            p_win.cratermaker_data_dir.as_deref(),
            Some(win_share.join("cratermaker").as_path())
        );
        assert_eq!(
            p_win.proj_data_dir.as_deref(),
            Some(win_share.join("proj").as_path())
        );

        // 3. Linux FHS layout (`/usr/bin/cratermaker-gui` + `/usr/share/cratermaker/hfield_model.nc`)
        let lin_usr = base.join("linux_usr");
        let lin_exe = lin_usr.join("bin").join("cratermaker-gui");
        let lin_share = lin_usr.join("share");
        fs::create_dir_all(lin_exe.parent().unwrap()).unwrap();
        fs::create_dir_all(lin_share.join("cratermaker")).unwrap();
        fs::write(&lin_exe, b"").unwrap();
        fs::write(lin_share.join("cratermaker/hfield_model.nc"), b"nc").unwrap();

        let p_lin = discover_bundle_paths(&lin_exe);
        assert_eq!(
            p_lin.cratermaker_data_dir.as_deref(),
            Some(lin_share.join("cratermaker").as_path())
        );
        assert!(p_lin.proj_data_dir.is_none());

        let _ = fs::remove_dir_all(&base);
    }
}
