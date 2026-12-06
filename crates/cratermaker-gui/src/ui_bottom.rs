//! Bottom Execution & Timeline Dock (`ui_bottom.rs`):
//! Phase 2 `Time` vs `N(D)` run controls, RNG seed, `▶ Run` / `⏸ Pause`, `⏭ Step 1 Interval`,
//! `+1 Crater`, `⑂ Branch to New sim_dir` toggle, `Live Intra-Interval` toggle,
//! multi-interval scrubber, and live progress bar.

use crate::app::{CratermakerApp, Message};
use cratermaker_components::simulation::RunScheduleMode;
use iced::widget::{
    Space, button, column, container, pick_list, progress_bar, row, slider, text, text_input,
    toggler,
};
use iced::{Alignment, Color, Element, Length};

/// Messages emitted by the Bottom Execution & Timeline Dock.
#[derive(Debug, Clone)]
pub enum BottomMsg {
    ModeSelected(RunScheduleMode),
    TimeStartInput(String),
    TimeEndInput(String),
    DRefInput(String),
    NStartInput(String),
    NEndInput(String),
    NIntervalInput(String),
    SeedInput(String),
    RunOrPause,
    StepOneInterval,
    StepOneCrater,
    ToggleBranchOnRun(bool),
    ToggleLiveIntra(bool),
    TimelineScrub(f32),
}

const MODES: [RunScheduleMode; 2] = [RunScheduleMode::Time, RunScheduleMode::NumberDensity];

pub fn build_bottom_dock(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let running = app.worker.is_some();
    let read_only_watch = app.watch_monitor.is_some();

    let mode_picker = pick_list(&MODES[..], Some(v.schedule.mode), |m| {
        Message::Bottom(BottomMsg::ModeSelected(m))
    })
    .width(Length::Fixed(116.0))
    .text_size(12);

    let mut row1 = row![mode_picker].spacing(6).align_y(Alignment::Center);

    match v.schedule.mode {
        RunScheduleMode::Time => {
            row1 = row1
                .push(labeled_inline_input(
                    "Start (Ma)",
                    &app.inputs.sched_time_start,
                    !running,
                    |s| Message::Bottom(BottomMsg::TimeStartInput(s)),
                    66.0,
                ))
                .push(labeled_inline_input(
                    "End (Ma)",
                    &app.inputs.sched_time_end,
                    !running,
                    |s| Message::Bottom(BottomMsg::TimeEndInput(s)),
                    58.0,
                ));
        }
        RunScheduleMode::NumberDensity => {
            row1 = row1
                .push(labeled_inline_input(
                    "D_ref (m)",
                    &app.inputs.sched_d_ref,
                    !running,
                    |s| Message::Bottom(BottomMsg::DRefInput(s)),
                    62.0,
                ))
                .push(labeled_inline_input(
                    "N_start",
                    &app.inputs.sched_n_start,
                    !running,
                    |s| Message::Bottom(BottomMsg::NStartInput(s)),
                    66.0,
                ))
                .push(labeled_inline_input(
                    "N_end",
                    &app.inputs.sched_n_end,
                    !running,
                    |s| Message::Bottom(BottomMsg::NEndInput(s)),
                    56.0,
                ));
        }
    }

    row1 = row1
        .push(labeled_inline_input(
            "Intervals",
            &app.inputs.sched_ninterval,
            !running,
            |s| Message::Bottom(BottomMsg::NIntervalInput(s)),
            46.0,
        ))
        .push(labeled_inline_input(
            "Seed",
            &app.inputs.seed_str,
            !running,
            |s| Message::Bottom(BottomMsg::SeedInput(s)),
            56.0,
        ));

    let run_btn = if running {
        button(text("⏸ Pause").size(12))
            .padding([5, 12])
            .style(button::danger)
            .on_press(Message::Bottom(BottomMsg::RunOrPause))
    } else {
        button(text("▶ Run").size(12))
            .padding([5, 12])
            .style(button::primary)
            .on_press_maybe((!read_only_watch).then_some(Message::Bottom(BottomMsg::RunOrPause)))
    };

    let step_iv_btn = button(text("⏭ +1 Interval").size(12))
        .padding([5, 9])
        .style(button::secondary)
        .on_press_maybe(
            (!running && !read_only_watch).then_some(Message::Bottom(BottomMsg::StepOneInterval)),
        );

    let step_crater_btn = button(text("+1 Crater").size(12))
        .padding([5, 9])
        .style(button::secondary)
        .on_press_maybe(
            (!running && !read_only_watch).then_some(Message::Bottom(BottomMsg::StepOneCrater)),
        );

    let branch_btn = button(
        text(if v.branch_on_run {
            "⑂ Branch: ON"
        } else {
            "⑂ Branch: OFF"
        })
        .size(11.5),
    )
    .padding([5, 9])
    .style(if v.branch_on_run {
        button::success
    } else {
        button::secondary
    })
    .on_press(Message::Bottom(BottomMsg::ToggleBranchOnRun(
        !v.branch_on_run,
    )));

    let live_toggle = toggler(v.live_intra_interval)
        .label("Live Intra")
        .on_toggle(|b| Message::Bottom(BottomMsg::ToggleLiveIntra(b)))
        .text_size(11.5);

    row1 = row1
        .push(run_btn)
        .push(step_iv_btn)
        .push(step_crater_btn)
        .push(branch_btn)
        .push(live_toggle)
        .push(Space::new().width(Length::Fill))
        .push(
            text(v.interval_summary())
                .size(12)
                .color(Color::from_rgb(0.60, 0.84, 0.98)),
        );

    // Row 2: Timeline scrubber + status/progress
    let n_iv = v.scene.intervals.len();
    let max_iv = (n_iv.saturating_sub(1)) as f32;
    let cur_iv = v.scene.current_interval_idx as f32;

    let scrub_el: Element<'_, Message> = if n_iv > 1 && !running {
        slider(0.0..=max_iv, cur_iv, |val| {
            Message::Bottom(BottomMsg::TimelineScrub(val))
        })
        .step(1.0)
        .width(Length::Fixed(320.0))
        .into()
    } else {
        container(progress_bar(0.0..=1.0, app.worker_progress_frac).girth(8.0))
            .width(Length::Fixed(240.0))
            .into()
    };

    let row2 = row![
        text("Timeline:")
            .size(11.5)
            .color(Color::from_rgb(0.68, 0.76, 0.88)),
        scrub_el,
        text(&v.status_text)
            .size(11.5)
            .color(Color::from_rgb(0.76, 0.82, 0.92)),
    ]
    .spacing(10)
    .align_y(Alignment::Center);

    container(column![row1, row2].spacing(6))
        .padding([7, 12])
        .width(Length::Fill)
        .style(|_| container::Style {
            background: Some(Color::from_rgb(0.082, 0.094, 0.130).into()),
            ..Default::default()
        })
        .into()
}

fn labeled_inline_input<'a>(
    label: &'a str,
    val: &'a str,
    enabled: bool,
    on_change: impl Fn(String) -> Message + 'a,
    width: f32,
) -> Element<'a, Message> {
    row![
        text(label)
            .size(11)
            .color(Color::from_rgb(0.70, 0.76, 0.86)),
        text_input("", val)
            .on_input_maybe(enabled.then_some(on_change))
            .size(11.5)
            .padding([3, 5])
            .width(Length::Fixed(width)),
    ]
    .spacing(4)
    .align_y(Alignment::Center)
    .into()
}
