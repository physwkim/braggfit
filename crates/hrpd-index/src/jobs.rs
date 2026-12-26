//! Jobs that threads share. A search ends with the first job, in their order, that finds a cell
//! good enough: those before it are finished and those after it do not count, so that the threads
//! and their speed do not change what is found.

use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::index::{Control, hold};
use crate::merit::Cell;

pub(crate) struct Job<'a> {
    number: usize,
    /// The first job so far that ended the search.
    last: &'a AtomicUsize,
    control: &'a Control<'a>,
    ended: bool,
    pub found: Vec<Cell>,
    pub tried: u64,
}

impl Job<'_> {
    pub fn over(&self) -> bool {
        self.ended || self.last.load(Ordering::Relaxed) < self.number || self.control.stopped()
    }

    /// Keeps a cell, which ends the search if it is `enough`.
    pub fn keep(&mut self, cell: Cell, enough: bool) {
        if enough {
            self.ended = true;
            self.last.fetch_min(self.number, Ordering::Relaxed);
        }
        hold(&mut self.found, cell);
    }
}

/// The cells of the jobs up to the one that ends the search.
pub(crate) fn run(
    control: &Control<'_>,
    count: usize,
    one: impl Fn(usize, &mut Job<'_>) + Sync,
) -> Vec<Cell> {
    let next = AtomicUsize::new(0);
    let last = AtomicUsize::new(usize::MAX);
    let done = Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for _ in 0..control.threads.clamp(1, count.max(1)) {
            scope.spawn(|| {
                loop {
                    let number = next.fetch_add(1, Ordering::Relaxed);
                    let mut job = Job {
                        number,
                        last: &last,
                        control,
                        ended: false,
                        found: Vec::new(),
                        tried: 0,
                    };
                    if number >= count || job.over() {
                        break;
                    }
                    one(number, &mut job);
                    done.lock().unwrap().push((number, job.tried, job.found));
                }
            });
        }
    });
    let mut done = done.into_inner().unwrap();
    done.sort_by_key(|(number, ..)| *number);
    let last = last.into_inner();
    let mut all = Vec::new();
    for (_, tried, found) in done.into_iter().take_while(|(number, ..)| *number <= last) {
        control.note(tried);
        for cell in found {
            hold(&mut all, cell);
        }
    }
    all
}
