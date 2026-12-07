#![cfg_attr(
    all(target_os = "windows", not(debug_assertions)),
    windows_subsystem = "windows"
)]
//! Entry point for `cratermaker-gui`.

use cratermaker_gui::wgpu_renderer::TerrainGpuRenderer;
use cratermaker_gui::{CliOptions, ViewerState};

fn main() -> Result<(), String> {
    cratermaker_gui::bundle::init_bundle_environment();

    let cli = CliOptions::parse_from_env()?;
    if cli.show_help {
        println!("{}", CliOptions::usage_text());
        return Ok(());
    }
    if cli.show_version {
        println!("cratermaker-gui {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if cli.self_test {
        return cratermaker_gui::selftest::run(cli.self_test_url.as_deref());
    }
    if cli.list_presets {
        for p in cratermaker_gui::scene::discover_presets() {
            println!("{}", p.label);
        }
        return Ok(());
    }

    if let Some(out_png) = cli.screenshot_path.clone() {
        let mut state = ViewerState::from_cli(&cli)?;
        TerrainGpuRenderer::render_headless_png(&mut state, cli.width, cli.height, &out_png)?;
        println!(
            "[cratermaker-gui] Rendered '{}' ({}x{}, {} tris) -> {}",
            state.scene.title,
            cli.width,
            cli.height,
            state.mesh().active_faces,
            out_png.display()
        );
        return Ok(());
    }

    cratermaker_gui::app::run_gui(cli)
}
