use std::{
    fmt,
    hash::{Hash, Hasher},
    ops::{Deref, DerefMut},
};

/// Largest Adams filtration retained by the computation.
///
/// Adams filtration is the length of a word.
pub const MAX_ADAMS_FILTRATION: usize = 30;
pub const MAX_DEGREE: u32 = 2 * (MAX_ADAMS_FILTRATION as u32 - 3) + 1;

#[derive(Clone, Copy)]
pub struct Word {
    entries: [u8; MAX_ADAMS_FILTRATION],
    len: u8,
}

impl Word {
    /// Construct an empty word.
    pub fn new() -> Self {
        Self {
            entries: [0; MAX_ADAMS_FILTRATION],
            len: 0,
        }
    }

    /// Adams filtration, equal to the number of lambda generators.
    pub fn filtration(&self) -> u32 {
        u32::from(self.len)
    }

    /// Internal degree `t = sum(r_i + 1)`.
    pub fn internal_degree(&self) -> u32 {
        self.iter().map(|&entry| u32::from(entry) + 1).sum()
    }

    /// Stem `q = t - s`, where `s` is the Adams filtration.
    pub fn stem(&self) -> u32 {
        self.internal_degree() - self.filtration()
    }

    /// Copy a word into inline storage.
    ///
    /// # Panics
    ///
    /// Panics if the word's length exceeds [`MAX_ADAMS_FILTRATION`].
    pub fn from_slice(entries: &[u8]) -> Self {
        let mut word = Self::new();
        word.extend_from_slice(entries);
        word
    }

    /// Append one entry.
    ///
    /// # Panics
    ///
    /// Panics if the word is already at [`MAX_ADAMS_FILTRATION`].
    pub fn push(&mut self, entry: u8) {
        assert!(
            self.len() < MAX_ADAMS_FILTRATION,
            "word exceeds maximum Adams filtration {MAX_ADAMS_FILTRATION}"
        );
        self.entries[self.len()] = entry;
        self.len += 1;
    }

    /// Remove and return the final entry, if present.
    pub fn pop(&mut self) -> Option<u8> {
        if self.is_empty() {
            return None;
        }
        self.len -= 1;
        Some(self.entries[self.len()])
    }

    /// Append entries from a slice.
    ///
    /// # Panics
    ///
    /// Panics if the resulting length exceeds [`MAX_ADAMS_FILTRATION`].
    pub fn extend_from_slice(&mut self, entries: &[u8]) {
        let start = self.len();
        let end = start + entries.len();
        assert!(
            end <= MAX_ADAMS_FILTRATION,
            "word exceeds maximum Adams filtration {MAX_ADAMS_FILTRATION}"
        );
        self.entries[start..end].copy_from_slice(entries);
        self.len = end as u8;
    }
}

impl Default for Word {
    fn default() -> Self {
        Self::new()
    }
}

impl Deref for Word {
    type Target = [u8];

    fn deref(&self) -> &Self::Target {
        &self.entries[..usize::from(self.len)]
    }
}

impl DerefMut for Word {
    fn deref_mut(&mut self) -> &mut Self::Target {
        let len = self.len();
        &mut self.entries[..len]
    }
}

impl fmt::Debug for Word {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.debug_list().entries(self.iter()).finish()
    }
}

impl PartialEq for Word {
    fn eq(&self, other: &Self) -> bool {
        self.deref() == other.deref()
    }
}

impl Eq for Word {}

impl Ord for Word {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.deref().cmp(other.deref())
    }
}

impl PartialOrd for Word {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Hash for Word {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.deref().hash(state);
    }
}
