//! Bottom Video Timeline Playback & Scrubber Dock (`ui_bottom.rs`):
//! Standard video transport controls for stepping and playing across saved simulation intervals:
//! `|<` (Interval 0), `<<` (-10 intervals), `<` (-1 interval), `|>` / `||` (Play/Pause),
//! `>` (+1 interval), `>>` (+10 intervals), `>|` (Last interval), plus full-width scrubber slider,
//! FPS speed selector, Loop toggle, and live status readout.

use crate::app::{CratermakerApp, Message};
use crate::ui_left::LeftMsg;
use iced::widget::{
    Space, button, checkbox, column, container, pick_list, progress_bar, row, slider, text,
};
use iced::{Alignment, Element, Length, Theme};

const SPEED_PICKER_WIDTH: f32 = 72.0;
const STATUS_PROGRESS_WIDTH: f32 = 120.0;
const STATUS_PROGRESS_GIRTH: f32 = 5.0;

/// Playback rate options for watching saved simulation intervals animate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlaybackSpeed {
    /// 1 interval per second.
    Fps1,
    /// 2 intervals per second.
    Fps2,
    /// 4 intervals per second.
    Fps4,
    /// 8 intervals per second.
    Fps8,
}

impl PlaybackSpeed {
    /// All selectable playback rates.
    pub const ALL: [PlaybackSpeed; 4] = [Self::Fps1, Self::Fps2, Self::Fps4, Self::Fps8];

    /// Frames (intervals) per second.
    pub fn fps(self) -> f32 {
        match self {
            Self::Fps1 => 1.0,
            Self::Fps2 => 2.0,
            Self::Fps4 => 4.0,
            Self::Fps8 => 8.0,
        }
    }
}

impl std::fmt::Display for PlaybackSpeed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Fps1 => f.write_str("1 fps"),
            Self::Fps2 => f.write_str("2 fps"),
            Self::Fps4 => f.write_str("4 fps"),
            Self::Fps8 => f.write_str("8 fps"),
        }
    }
}

/// Messages emitted by the Bottom Video Timeline Scrubber.
#[derive(Debug, Clone)]
pub enum BottomMsg {
    /// Jump to the first saved interval (`Interval 0`).
    GoFirst,
    /// Step backward by up to 10 intervals.
    StepBack10,
    /// Step backward by 1 interval.
    StepBack1,
    /// Toggle timeline playback / pause.
    TogglePlay,
    /// Step forward by 1 interval.
    StepForward1,
    /// Step forward by up to 10 intervals.
    StepForward10,
    /// Jump to the last saved interval.
    GoLast,
    /// Scrub directly to slider position.
    TimelineScrub(f32),
    /// Change animation playback rate.
    SpeedSelected(PlaybackSpeed),
    /// Toggle loop-to-start at the final interval.
    ToggleLoop(bool),
}

/// Build the bottom timeline scrubber and status dock element.
pub fn build_bottom_dock(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let worker_busy = app.worker.is_some();
    let n_iv = v.scene.intervals.len();
    let last_idx = n_iv.saturating_sub(1);
    let cur_idx = v.scene.current_interval_idx.min(last_idx);

    let can_scrub = n_iv > 1 && !worker_busy;
    let can_back = can_scrub && cur_idx > 0;
    let can_fwd = can_scrub && cur_idx < last_idx;

    let first_btn = transport_btn(
        "|<",
        can_back.then_some(Message::Bottom(BottomMsg::GoFirst)),
    );
    let back10_btn = transport_btn(
        "<<",
        can_back.then_some(Message::Bottom(BottomMsg::StepBack10)),
    );
    let back1_btn = transport_btn(
        "<",
        can_back.then_some(Message::Bottom(BottomMsg::StepBack1)),
    );

    let play_btn = button(text(if app.playback_playing { "||" } else { "|>" }).size(12.5))
        .padding([4, 12])
        .style(if app.playback_playing {
            button::primary
        } else {
            button::secondary
        })
        .on_press_maybe(can_scrub.then_some(Message::Bottom(BottomMsg::TogglePlay)));

    let fwd1_btn = transport_btn(
        ">",
        can_fwd.then_some(Message::Bottom(BottomMsg::StepForward1)),
    );
    let fwd10_btn = transport_btn(
        ">>",
        can_fwd.then_some(Message::Bottom(BottomMsg::StepForward10)),
    );
    let last_btn = transport_btn(">|", can_fwd.then_some(Message::Bottom(BottomMsg::GoLast)));

    let max_slider = (last_idx.max(1)) as f32;
    let scrub_slider: Element<'_, Message> = if can_scrub {
        slider(0.0..=max_slider, cur_idx as f32, |val| {
            Message::Bottom(BottomMsg::TimelineScrub(val))
        })
        .step(1.0_f32)
        .width(Length::Fill)
        .into()
    } else {
        slider(0.0..=1.0, 0.0, |_| {
            Message::Bottom(BottomMsg::TimelineScrub(0.0))
        })
        .width(Length::Fill)
        .into()
    };

    let speed_picker = pick_list(&PlaybackSpeed::ALL[..], Some(app.playback_speed), |sp| {
        Message::Bottom(BottomMsg::SpeedSelected(sp))
    })
    .width(Length::Fixed(SPEED_PICKER_WIDTH))
    .text_size(11.5);

    let loop_chk = checkbox(app.playback_loop)
        .label("Loop")
        .on_toggle(|b| Message::Bottom(BottomMsg::ToggleLoop(b)))
        .text_size(11.5)
        .size(14);

    let row1 = row![
        first_btn,
        back10_btn,
        back1_btn,
        play_btn,
        fwd1_btn,
        fwd10_btn,
        last_btn,
        scrub_slider,
        speed_picker,
        loop_chk,
        text(v.interval_summary()).size(12),
    ]
    .spacing(6)
    .align_y(Alignment::Center);

    let mut row2 = row![text(&v.status_text).size(11).style(text::secondary)]
        .spacing(8)
        .align_y(Alignment::Center);

    if let Some(ref worker) = app.worker {
        let cancelling = worker.is_cancelling();
        row2 = row2.push(Space::new().width(Length::Fill)).push(
            container(
                progress_bar(0.0..=1.0, app.worker_progress_frac).girth(STATUS_PROGRESS_GIRTH),
            )
            .width(Length::Fixed(STATUS_PROGRESS_WIDTH)),
        );
        if worker.supports_pause() && !cancelling {
            row2 = row2.push(
                button(text("|| Pause").size(10.5))
                    .padding([2, 8])
                    .style(button::warning)
                    .on_press(Message::Left(LeftMsg::PauseSimulation)),
            );
        }
        row2 = row2.push(
            button(
                text(if cancelling {
                    "Cancelling..."
                } else {
                    "✕ Cancel"
                })
                .size(10.5),
            )
            .padding([2, 8])
            .style(button::danger)
            .on_press_maybe((!cancelling).then_some(Message::CancelActiveWorker)),
        );
    }

    container(column![row1, row2].spacing(4))
        .padding([6, 12])
        .width(Length::Fill)
        .style(|theme: &Theme| {
            let ext = theme.extended_palette();
            container::Style {
                background: Some(ext.background.weakest.color.into()),
                text_color: Some(ext.background.weakest.text),
                ..Default::default()
            }
        })
        .into()
}

fn transport_btn(label: &str, msg: Option<Message>) -> Element<'_, Message> {
    button(text(label).size(12))
        .padding([4, 9])
        .style(button::secondary)
        .on_press_maybe(msg)
        .into()
}
