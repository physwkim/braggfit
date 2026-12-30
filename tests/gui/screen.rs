//! The whole window, drawn without a display.

use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, Sender, channel};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use braggfit::gui::session::Session;
use braggfit::gui::window::{App, Side};
use egui::Key;
use egui::{PointerButton, Rect};
use egui_kittest::kittest::{By, NodeT as _, Queryable as _};
use egui_kittest::{Harness, Node};
use egui_wgpu::{WgpuSetup, WgpuSetupCreateNew, wgpu};

use crate::common::folder;

pub const SIZES: [[f32; 2]; 2] = [[1280.0, 800.0], [1920.0, 1080.0]];

/// A graphics card, or the processor where there is none; without this egui_kittest draws with the
/// processor where it can.
pub fn card() -> WgpuSetup {
    let mut setup = WgpuSetupCreateNew::without_display_handle();
    setup.native_adapter_selector = Some(Arc::new(|adapters, _| {
        let of = |kind| {
            let mut own = adapters.iter();
            own.find(|adapter| adapter.get_info().device_type == kind)
        };
        let card = of(wgpu::DeviceType::DiscreteGpu).or_else(|| of(wgpu::DeviceType::Cpu));
        let card = card.ok_or("there is no graphics card")?;
        println!("drawn by {}", card.get_info().name);
        Ok(card.clone())
    }));
    WgpuSetup::CreateNew(setup)
}

/// In one frame: with one for each event, as `Node::click` has them, an answer of another thread
/// may move what is aimed at before the button goes down.
pub fn press<T>(harness: &mut Harness<'_, T>, at: Rect, button: PointerButton) {
    let pos = at.center();
    let events = &mut harness.input_mut().events;
    events.push(egui::Event::PointerMoved(pos));
    events.extend([true, false].map(|pressed| egui::Event::PointerButton {
        pos,
        button,
        pressed,
        modifiers: egui::Modifiers::NONE,
    }));
    harness.step();
}

pub struct Screen {
    /// Boxed: a test that opens several windows would run out of stack.
    pub harness: Box<Harness<'static, App>>,
    /// Given in turn to whoever asks for files.
    pub picks: Arc<Mutex<Vec<Vec<PathBuf>>>>,
    /// Asked in place of `picks`, once.
    late: Arc<Mutex<Option<Receiver<Vec<PathBuf>>>>>,
    /// The name for a new file that the last question came with.
    pub offered: Arc<Mutex<Option<String>>>,
}

impl Screen {
    pub fn new(name: &str, input: Option<&Path>) -> Self {
        Self::sized(name, input, SIZES[0])
    }

    pub fn sized(name: &str, input: Option<&Path>, size: [f32; 2]) -> Self {
        Self::drawn_by(egui_kittest::wgpu::default_wgpu_setup(), name, input, size)
    }

    pub fn drawn_by(setup: WgpuSetup, name: &str, input: Option<&Path>, size: [f32; 2]) -> Self {
        let folder = match input {
            Some(input) => input.parent().unwrap().to_owned(),
            None => folder(name),
        };
        let picks = Arc::new(Mutex::new(Vec::<Vec<PathBuf>>::new()));
        let offered = Arc::new(Mutex::new(None));
        let late = Arc::new(Mutex::new(None::<Receiver<Vec<PathBuf>>>));
        let chooser = {
            let (picks, offered) = (Arc::clone(&picks), Arc::clone(&offered));
            let late = Arc::clone(&late);
            Box::new(move |question: braggfit::gui::files::Question| {
                *offered.lock().unwrap() = question.new;
                if let Some(late) = late.lock().unwrap().take() {
                    return Box::new(move || late.recv().unwrap_or_default())
                        as braggfit::gui::files::Pending;
                }
                let mut picks = picks.lock().unwrap();
                let paths = match picks.is_empty() {
                    true => Vec::new(),
                    false => picks.remove(0),
                };
                Box::new(move || paths)
            })
        };
        let (input, home) = (input.map(Path::to_owned), folder);
        let mut harness = Harness::builder()
            .with_size(size)
            .with_max_steps(400)
            .with_theme(match size == SIZES[0] {
                true => egui::Theme::Light,
                false => egui::Theme::Dark,
            })
            .wgpu_setup(setup)
            .build_eframe(move |cc| {
                // As eframe does it.
                let fonts = egui_system_font_provider::SystemFontProvider::new();
                cc.egui_ctx.add_font_provider(Arc::new(fonts));
                let reader = Arc::new(braggfit::cli::read);
                let settings = Some(home.join("settings"));
                App::new(cc, input, home, reader, chooser, settings).unwrap()
            });
        harness.step();
        Self {
            harness: Box::new(harness),
            picks,
            late,
            offered,
        }
    }

    pub fn session(&self) -> &Session {
        &self.harness.state().session
    }

    #[track_caller]
    pub fn until(&mut self, what: &str, mut check: impl FnMut(&Self) -> bool) {
        let mut start = Instant::now();
        let mut before = (None, false);
        loop {
            self.harness.step();
            // How long a job or a change takes is up to the computer; many tell of no progress.
            let session = self.session();
            let job = session.view().running().map(|job| {
                let iteration = job.step.as_ref().map(|step| step.iteration);
                (job.id, iteration, job.files.len(), job.runs.len())
            });
            let now = (job, session.pending());
            let limit = match now {
                (None, false) => Duration::from_secs(60),
                _ => Duration::from_secs(600),
            };
            if now != before {
                (start, before) = (Instant::now(), now);
            }
            if check(self) {
                // The state may have come after this frame was drawn.
                self.harness.step();
                return;
            }
            if start.elapsed() > limit {
                self.fail(&format!("no {what}"));
            }
            std::thread::sleep(Duration::from_millis(5));
        }
    }

    /// A picture and every name on the screen.
    #[track_caller]
    fn fail(&mut self, what: &str) -> ! {
        self.picture("late");
        let texts = By::new().role(egui::accesskit::Role::Label);
        let texts = self.harness.query_all(texts);
        let texts: Vec<String> = texts
            .filter_map(|text| text.accesskit_node().value())
            .collect();
        panic!(
            "{what}, see the picture \"late\"; on the screen:\n{}  {}",
            self.names(),
            texts.join("\n  ")
        );
    }

    pub fn names(&self) -> String {
        let named = By::new().predicate(|node| node.label().is_some());
        let nodes = self.harness.query_all(named);
        let lines = nodes.map(|node| {
            let node = node.accesskit_node();
            let value = node.value().map(|value| format!(" = {value}"));
            let (role, label) = (node.role(), node.label().unwrap_or_default());
            format!("  {role:?} {label}{}\n", value.unwrap_or_default())
        });
        lines.collect()
    }

    /// Waits for the only one with this name, as an answer from another thread may bring it.
    #[track_caller]
    fn wait_for(&mut self, name: &str, part: bool) {
        let start = Instant::now();
        let mut before = None;
        loop {
            let places: Vec<_> = match part {
                true => (self.harness.query_all_by_label_contains(name))
                    .map(|node| node.rect())
                    .collect(),
                false => (self.harness.query_all_by_label(name))
                    .map(|node| node.rect())
                    .collect(),
            };
            let count = places.len();
            // A form that has just got another line is not where it was, and a click would miss.
            if count == 1 && before.as_ref() == Some(&places) {
                return;
            }
            before = Some(places);
            if start.elapsed() > Duration::from_secs(60) {
                self.fail(&format!("{count} of \"{name}\""));
            }
            if count != 1 {
                std::thread::sleep(Duration::from_millis(5));
            }
            self.harness.step();
        }
    }

    /// Nothing runs, no file is asked for, everything is answered and the curves are those of
    /// the present model.
    pub fn settle(&mut self) {
        loop {
            self.until("rest", Self::rests);
            for _ in 0..4 {
                self.harness.step();
            }
            // These frames may have asked for something.
            if self.rests() {
                return;
            }
        }
    }

    fn rests(&self) -> bool {
        let session = self.session();
        let wanted = session.wanted();
        // What a tool works out on a thread of its own shows a spinner until it is there.
        let mut waits = self
            .harness
            .query_all_by_role(egui::accesskit::Role::ProgressIndicator);
        !self.harness.state().asks_for_files()
            && !session.pending()
            && session.view().running().is_none()
            && wanted.now == Some(session.view().now())
            && session.shown().is_some_and(|shown| shown.wanted == wanted)
            && waits.next().is_none()
    }

    pub fn opened(name: &str, input: &Path, size: [f32; 2]) -> Self {
        Self::sized(name, Some(input), size).ready()
    }

    pub fn ready(self) -> Self {
        let mut screen = self;
        screen.until("model", |s| !s.session().view().rows.is_empty());
        screen.settle();
        screen
    }

    pub fn sees(&self, text: &str) -> bool {
        self.harness
            .query_all_by_label_contains(text)
            .next()
            .is_some()
    }

    /// Clicks in the middle of a place of the last frame.
    pub fn press(&mut self, at: Rect) {
        press(&mut self.harness, at, PointerButton::Primary);
    }

    #[track_caller]
    pub fn click(&mut self, label: &str) {
        self.wait_for(label, false);
        let at = self.harness.get_by_label(label).rect();
        self.press(at);
        self.harness.step();
    }

    /// Clicks an entry of an open menu, which may have to scroll for it.
    #[track_caller]
    pub fn take(&mut self, label: &str) {
        self.wait_for(label, false);
        self.harness.get_by_label(label).scroll_to_me();
        self.harness.run_steps(20);
        self.click(label);
    }

    /// The only button of that name, where other things have it too.
    #[track_caller]
    pub fn click_button(&mut self, label: &str) {
        let role = egui::accesskit::Role::Button;
        let at = self.harness.get_by_role_and_label(role, label).rect();
        self.press(at);
        self.harness.step();
    }

    /// Opens a part of the drawer, whatever is open now.
    #[track_caller]
    pub fn drawer(&mut self, label: &str) {
        let app = self.harness.state();
        if !app.drawer_open || format!("{:?}", app.drawer) != label {
            self.click(label);
        }
        self.harness.run_steps(3);
    }

    #[track_caller]
    pub fn tool(&mut self, label: &str) {
        self.click("Tools");
        self.click(label);
    }

    /// The only one whose name has `part` in it.
    #[track_caller]
    pub fn click_part(&mut self, part: &str) {
        self.wait_for(part, true);
        let at = self.harness.get_by_label_contains(part).rect();
        self.press(at);
        self.harness.step();
    }

    /// Scrolls to something on the right, and goes through the steps and then the tools if it is in
    /// another one.
    #[track_caller]
    pub fn reach(&mut self, label: &str) {
        let start = Instant::now();
        let here = self.harness.state().side;
        let steps = braggfit::gui::steps::NUMBERED.map(Side::Step);
        let sides = [here].into_iter().chain(steps).chain([Side::All]);
        let mut sides = sides
            .chain(braggfit::gui::window::Part::TOOLS.map(Side::Part))
            .cycle();
        while self.harness.query_all_by_label(label).next().is_none()
            && start.elapsed() < Duration::from_secs(60)
        {
            self.harness.state_mut().side = sides.next().unwrap();
            self.harness.run_steps(2);
        }
        self.wait_for(label, false);
        self.harness.get_by_label(label).scroll_to_me();
        self.harness.run_steps(20);
    }

    /// The answer to the next question for a file.
    pub fn pick(&mut self, path: &Path) {
        self.pick_all(&[path]);
    }

    /// All of them at once, where many may be chosen.
    pub fn pick_all(&mut self, paths: &[&Path]) {
        let paths = paths.iter().map(|path| path.to_path_buf()).collect();
        self.picks.lock().unwrap().push(paths);
    }

    /// The next question for a file stays open until something is sent.
    pub fn pick_later(&mut self) -> Sender<Vec<PathBuf>> {
        let (sender, receiver) = channel();
        *self.late.lock().unwrap() = Some(receiver);
        sender
    }

    /// Answers a question that nobody waits for any more.
    #[track_caller]
    pub fn too_late(&mut self, asked: &Sender<Vec<PathBuf>>, path: &Path) {
        asked.send(vec![path.to_owned()]).unwrap();
        let name = path.file_name().unwrap().to_string_lossy();
        let words = format!("{name} was not used: what it was chosen for is closed");
        self.until("the late answer", |s| s.sees(&words));
    }

    pub fn close_button(&mut self) {
        let root = egui::ViewportId::ROOT;
        let input = self.harness.input_mut();
        let window = input.viewports.get_mut(&root).unwrap();
        window.events.push(egui::ViewportEvent::Close);
        self.harness.step();
        let input = self.harness.input_mut();
        input.viewports.get_mut(&root).unwrap().events.clear();
        self.harness.step();
    }

    /// Whether the last frame let the window go.
    pub fn closes(&self) -> bool {
        self.harness.state().closing()
    }

    #[track_caller]
    pub fn node<'a>(&'a self, label: &'a str) -> Node<'a> {
        let count = self.harness.query_all_by_label(label).count();
        assert_eq!(count, 1, "of \"{label}\" on the screen:\n{}", self.names());
        self.harness.get_by_label(label)
    }

    /// Types into a field in the place of what it has.
    #[track_caller]
    pub fn enter(&mut self, field: &str, text: &str) {
        self.typed(field, text);
        self.harness.key_press(Key::Enter);
        self.harness.step();
        self.harness.step();
    }

    #[track_caller]
    pub fn typed(&mut self, field: &str, text: &str) {
        self.click(field);
        self.harness
            .key_press_modifiers(egui::Modifiers::COMMAND, Key::A);
        match text {
            "" => self.harness.key_press(Key::Delete),
            text => self.node(field).type_text(text),
        }
        self.harness.step();
        self.harness.step();
    }

    pub fn picture(&mut self, name: &str) {
        let image = self.harness.render().unwrap();
        let size = (image.width(), image.height());
        let folder = crate::scratch::folder().join("braggfit-gui/pictures");
        std::fs::create_dir_all(&folder).unwrap();
        let path = folder.join(format!("{name}-{}x{}.png", size.0, size.1));
        image.save(path).unwrap();
    }
}

/// The button goes down by as much as a line that comes in above it.
#[test]
fn a_click_lands_where_the_layout_moves_at_once() {
    let mut harness = Harness::new_ui_state(
        |ui, (frames, clicks): &mut (u32, u32)| {
            *frames += 1;
            ui.add_space(f32::from(*frames as u16 % 2) * 144.0);
            *clicks += u32::from(ui.button("aim").clicked());
        },
        (0, 0),
    );
    harness.run_steps(3);
    let at = harness.get_by_label("aim").rect();
    press(&mut harness, at, PointerButton::Primary);
    assert_eq!(harness.state().1, 1);
}
