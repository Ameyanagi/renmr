//! Applied analysis changes share a single timeline across experiments.
//! Navigating, zooming and export keep the redo branch available.
use super::*;

pub(super) struct Snapshot {
    action: &'static str,
    target: usize,
    batch_count: Option<usize>,
    indirect_selected: Option<f64>,
    atom: Option<u64>,
    overlays: Vec<usize>,
    stack_order: Vec<usize>,
    stack: StackSettings,
    background: bool,
    blank_scale: String,
    component: Option<usize>,
    process: bool,
    qnmr: bool,
    tool: Tool,
    selected: Option<f64>,
    selected_volume_2d: Option<usize>,
    source: String,
    active: usize,
    documents: Vec<Document>,
    draft: crate::simulation::Draft,
    spin_library: Option<Arc<Vec<u8>>>,
    results: Option<Rankings>,
    sheet: Sheet,
    query: String,
    choices: Vec<String>,
    compare: bool,
}

impl Workspace {
    pub fn previous_fit_error(&self) -> Option<f64> {
        let last = self.snapshots.last()?;
        let d = self.docs.get(self.active)?;
        let old = last.documents.get(self.active)?;
        let a = d.analysis.as_ref()?;
        let b = old.analysis.as_ref()?;
        (last.active == self.active
            && Arc::ptr_eq(&d.spectrum, &old.spectrum)
            && a.local_error.is_none()
            && b.local_error.is_none()
            && a.fit.evaluations != 0
            && !Arc::ptr_eq(a, b)
            && (a.fit.relative_error - b.fit.relative_error).abs() >= 0.0005)
            .then_some(b.fit.relative_error)
    }
    pub fn can_restore(&self) -> bool {
        !self.snapshots.is_empty()
    }
    pub(super) fn last_applied_processing(&self) -> bool {
        self.snapshots.last().is_some_and(|s| {
            s.batch_count.is_none()
                && s.active == self.active
                && s.documents[self.active].history.len() + 1
                    == self.docs[self.active].history.len()
        })
    }
    pub fn undo_name(&self) -> Option<&'static str> {
        self.snapshots.last().map(|s| s.action)
    }
    pub fn redo_name(&self) -> Option<&'static str> {
        self.redos.last().map(|s| s.action)
    }
    pub(crate) fn history_tip(&self, redo: bool) -> Option<String> {
        let (entry, verb, keys) = if redo {
            (self.redos.last()?, "Redo", "Cmd/Ctrl+Shift+Z")
        } else {
            (self.snapshots.last()?, "Undo", "Cmd/Ctrl+Z")
        };
        let subject = match entry.batch_count {
            Some(n) => format!("{n} spectra"),
            None => entry.documents[entry.target].name.clone(),
        };
        Some(format!("{verb} {} · {subject}   {keys}", entry.action))
    }
    pub(super) fn checkpoint(&mut self, action: &'static str) {
        self.checkpoint_inner(action, None);
    }
    pub(super) fn checkpoint_batch(&mut self, action: &'static str, count: usize) {
        self.checkpoint_inner(action, Some(count));
    }
    fn checkpoint_inner(&mut self, action: &'static str, batch_count: Option<usize>) {
        if self.docs.is_empty() {
            return;
        }
        // Buffers and fitted traces are shared through Arc. Avoid retaining a long
        // processing history of full 2D matrices in memory.
        let limit = if self.docs.iter().any(|d| d.spectrum.axes.len() == 2) {
            3
        } else {
            12
        };
        self.redos.clear();
        if self.snapshots.len() >= limit {
            self.snapshots.remove(0);
        }
        self.snapshots
            .push(self.capture(action, self.active, batch_count));
    }
    fn capture(&self, action: &'static str, target: usize, batch_count: Option<usize>) -> Snapshot {
        Snapshot {
            action,
            target,
            batch_count,
            indirect_selected: self.indirect_selected,
            atom: self.atom,
            overlays: self.overlays.clone(),
            stack_order: self.stack_order.clone(),
            stack: self.stack,
            background: self.background,
            blank_scale: self.blank_scale.clone(),
            component: self.component,
            process: self.tab == Tab::Process,
            qnmr: self.tab == Tab::Qnmr,
            tool: self.tool,
            selected: self.selected,
            selected_volume_2d: self.selected_volume_2d,
            source: self.source.clone(),
            active: self.active,
            documents: self.docs.clone(),
            draft: self.simulation.clone(),
            spin_library: self.spin_library.clone(),
            results: self.results.clone(),
            sheet: self.sheet,
            query: self.formula.clone(),
            choices: self.choices.clone(),
            compare: self.compare,
        }
    }

    pub(super) fn restore_edit(&mut self, redo: bool) -> Task<Msg> {
        let Some(s) = (if redo {
            self.redos.pop()
        } else {
            self.snapshots.pop()
        }) else {
            return Task::none();
        };
        self.cancel();
        let current = self.capture(
            s.action,
            s.target.min(self.docs.len().saturating_sub(1)),
            s.batch_count,
        );
        if redo {
            self.snapshots.push(current);
        } else {
            self.redos.push(current);
        }
        let undo_difference =
            self.docs.len() > s.documents.len() && self.docs[self.active].difference.is_some();
        self.set_structure(s.source);
        self.docs = s.documents;
        self.active = s.active;
        self.select(s.active);
        self.sheet = s.sheet;
        self.tool = s.tool;
        self.selected = s.selected;
        self.indirect_selected = s.indirect_selected;
        self.selected_volume_2d = s.selected_volume_2d;
        self.j_draft = None;
        self.assign_mode = false;
        self.atom = s.atom;
        self.simulation = s.draft;
        self.spin_library = s.spin_library;
        self.overlays = s.overlays;
        self.stack_order = s.stack_order;
        self.stack = s.stack;
        self.prune_overlays();
        self.background = undo_difference || s.background;
        self.blank_scale = s.blank_scale;
        self.component = s.component;
        self.results = s.results;
        self.formula = s.query;
        self.choices = s.choices;
        self.compare = s.compare;
        self.tab = if s.process || undo_difference {
            Tab::Process
        } else if s.qnmr && self.docs[self.active].spectrum.axes.len() == 1 {
            Tab::Qnmr
        } else if self.docs[self.active].mixture.is_some() && self.sheet == Sheet::Simulation {
            Tab::Mixture
        } else {
            Tab::Structure
        };
        let subject = match s.batch_count {
            Some(n) => format!("{n} spectra"),
            None => self.docs[s.target].name.clone(),
        };
        self.status = format!(
            "{} {} · {subject}",
            if redo { "Redid" } else { "Undid" },
            s.action,
        );
        self.reveal_row()
    }
}
