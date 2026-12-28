//! Jobs that threads share. A search ends with the first job, in their order, that finds a cell
//! good enough: those before it are finished and those after it do not count, so that the threads
//! and their speed do not change what is found.

use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};

use crate::index::{Control, hold};
use crate::merit::Cell;

pub(crate) struct Job<'a> {
    /// Whether a job before this one ended the search.
    late: Arc<AtomicBool>,
    control: &'a Control<'a>,
    ended: bool,
    pub found: Vec<Cell>,
    pub tried: u64,
}

impl Job<'_> {
    pub fn over(&self) -> bool {
        self.ended || self.late.load(Ordering::Relaxed) || self.control.stopped()
    }

    /// Keeps a cell, which ends the search if it is `enough`.
    pub fn keep(&mut self, cell: Cell, enough: bool) {
        self.ended |= enough;
        hold(&mut self.found, cell);
    }
}

/// The place of a job in the order: what a job gives back has its place and one more number, and
/// so comes after it and before the next one.
type Place = Vec<u32>;

struct State<P> {
    open: BTreeMap<Place, P>,
    running: BTreeMap<Place, Arc<AtomicBool>>,
    done: BTreeMap<Place, (u64, Vec<Cell>)>,
}

struct Queue<P> {
    state: Mutex<State<P>>,
    changed: Condvar,
}

impl<P> Queue<P> {
    /// The first job that is open, once there is one; none when there will be no more.
    fn take(&self, control: &Control<'_>) -> Option<(Place, P, Arc<AtomicBool>)> {
        let mut state = self.state.lock().unwrap();
        loop {
            if control.stopped() {
                state.open.clear();
            }
            if let Some((place, piece)) = state.open.pop_first() {
                let late = Arc::new(AtomicBool::new(false));
                state.running.insert(place.clone(), late.clone());
                return Some((place, piece, late));
            }
            if state.running.is_empty() {
                return None;
            }
            state = self.changed.wait(state).unwrap();
        }
    }

    fn give(&self, place: Place, job: Job<'_>, rest: Vec<P>) {
        let mut state = self.state.lock().unwrap();
        state.running.remove(&place);
        if !job.late.load(Ordering::Relaxed) {
            if job.ended {
                state.open.split_off(&place);
                state.done.split_off(&place);
                for late in state.running.range(place.clone()..).map(|(_, late)| late) {
                    late.store(true, Ordering::Relaxed);
                }
            } else {
                for (piece, i) in rest.into_iter().zip(0..) {
                    let mut own = place.clone();
                    own.push(i);
                    state.open.insert(own, piece);
                }
            }
            state.done.insert(place, (job.tried, job.found));
        }
        drop(state);
        self.changed.notify_all();
    }
}

/// Lets the other threads go when a job panics, for they would wait for it.
struct Leave<'a, P>(&'a Queue<P>);

impl<P> Drop for Leave<'_, P> {
    fn drop(&mut self) {
        if std::thread::panicking()
            && let Ok(mut state) = self.0.state.lock()
        {
            state.open.clear();
            state.running.clear();
            drop(state);
            self.0.changed.notify_all();
        }
    }
}

/// The cells of the jobs up to the one that ends the search.
pub(crate) fn run(
    control: &Control<'_>,
    count: usize,
    one: impl Fn(usize, &mut Job<'_>) + Sync,
) -> Vec<Cell> {
    share(control, (0..count).collect(), |number, job| {
        one(number, job);
        Vec::new()
    })
}

/// The same for jobs that may give back parts of their work, which come next in the order. What a
/// job gives back must not depend on the time.
pub(crate) fn share<P: Send>(
    control: &Control<'_>,
    pieces: Vec<P>,
    one: impl Fn(P, &mut Job<'_>) -> Vec<P> + Sync,
) -> Vec<Cell> {
    let open = (pieces.into_iter().zip(0..)).map(|(piece, i)| (vec![i], piece));
    let queue = Queue {
        state: Mutex::new(State {
            open: open.collect(),
            running: BTreeMap::new(),
            done: BTreeMap::new(),
        }),
        changed: Condvar::new(),
    };
    let processors = std::thread::available_parallelism().map_or(1, usize::from);
    std::thread::scope(|scope| {
        for _ in 0..control.threads.clamp(1, processors) {
            scope.spawn(|| {
                let _leave = Leave(&queue);
                while let Some((place, piece, late)) = queue.take(control) {
                    let mut job = Job {
                        late,
                        control,
                        ended: false,
                        found: Vec::new(),
                        tried: 0,
                    };
                    let rest = one(piece, &mut job);
                    queue.give(place, job, rest);
                }
            });
        }
    });
    let mut all = Vec::new();
    for (tried, found) in queue.state.into_inner().unwrap().done.into_values() {
        control.note(tried);
        for cell in found {
            hold(&mut all, cell);
        }
    }
    all
}

/// The values of `one` from 0 to `n`, in order, which so many threads calculate `block` at a time.
pub(crate) fn each<T: Send + Sync>(
    threads: usize,
    n: usize,
    block: usize,
    one: impl Fn(usize) -> T + Sync,
) -> Vec<T> {
    let blocks: Vec<OnceLock<Vec<T>>> = (0..n.div_ceil(block)).map(|_| OnceLock::new()).collect();
    let next = AtomicUsize::new(0);
    let work = || {
        while let Some((at, own)) = {
            let at = next.fetch_add(1, Ordering::Relaxed);
            blocks.get(at).map(|own| (at, own))
        } {
            own.get_or_init(|| (at * block..n.min((at + 1) * block)).map(&one).collect());
        }
    };
    std::thread::scope(|scope| {
        for _ in 1..threads.min(blocks.len()) {
            scope.spawn(work);
        }
        work();
    });
    (blocks.into_iter())
        .flat_map(|own| own.into_inner().expect("every block was taken"))
        .collect()
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;
    use std::sync::atomic::AtomicU64;
    use std::sync::{Condvar, Mutex};
    use std::time::Duration;

    use super::{each, run};
    use crate::index::Control;

    #[test]
    fn no_more_threads_than_processors_share_the_jobs() {
        let processors = std::thread::available_parallelism().map_or(1, usize::from);
        let control = Control {
            threads: 1000,
            stop: &|| false,
            tried: AtomicU64::new(0),
        };
        let (begun, more) = (Mutex::new(HashSet::new()), Condvar::new());
        run(&control, processors + 1, |_, _| {
            let mut own = begun.lock().unwrap();
            own.insert(std::thread::current().id());
            more.notify_all();
            // No job ends while a further thread could still take one.
            let few = |own: &mut HashSet<_>| own.len() <= processors;
            drop(more.wait_timeout_while(own, Duration::from_millis(500), few));
        });
        assert!(begun.into_inner().unwrap().len() <= processors);
    }

    #[test]
    fn no_more_threads_than_allowed_work_and_the_order_stays() {
        let own = std::thread::current().id();
        for threads in [1, 3] {
            let made = each(threads, 1000, 7, |i| (i, std::thread::current().id()));
            assert!(made.iter().map(|(i, _)| *i).eq(0..1000));
            let used: HashSet<_> = made.iter().map(|(_, id)| *id).collect();
            assert!(used.len() <= threads);
            assert!(threads > 1 || used.contains(&own));
        }
        assert!(each(2, 0, 7, |i| i).is_empty());
    }
}
