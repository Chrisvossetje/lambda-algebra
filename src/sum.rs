use std::{fmt, iter::FromIterator, ops::Deref, slice, vec};

use crate::Word;

/// A finite sum of lambda words over `F_2`, stored in lexicographic order.
///
/// Each word occurs at most once. Adding a word already present cancels it.
#[derive(Clone, Default, Eq, PartialEq)]
pub struct Sum {
    terms: Vec<Word>,
}

impl Sum {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn singleton(word: Word) -> Self {
        Self { terms: vec![word] }
    }

    pub fn toggle(&mut self, word: Word) {
        match self.terms.binary_search(&word) {
            Ok(index) => {
                self.terms.remove(index);
            }
            Err(index) => self.terms.insert(index, word),
        }
    }

    /// Add another sum modulo two.
    pub fn xor_assign(&mut self, other: &Self) {
        if other.is_empty() {
            return;
        }
        if self.is_empty() {
            self.terms.clone_from(&other.terms);
            return;
        }

        let left = std::mem::take(&mut self.terms);
        let mut answer = Vec::with_capacity(left.len() + other.terms.len());
        let mut left = left.into_iter().peekable();
        let mut right = other.terms.iter().copied().peekable();

        while let (Some(a), Some(b)) = (left.peek(), right.peek()) {
            match a.cmp(b) {
                std::cmp::Ordering::Less => answer.push(left.next().unwrap()),
                std::cmp::Ordering::Greater => answer.push(right.next().unwrap()),
                std::cmp::Ordering::Equal => {
                    left.next();
                    right.next();
                }
            }
        }
        answer.extend(left);
        answer.extend(right);
        self.terms = answer;
    }
}

impl fmt::Debug for Sum {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.debug_set().entries(&self.terms).finish()
    }
}

impl Deref for Sum {
    type Target = [Word];

    fn deref(&self) -> &Self::Target {
        &self.terms
    }
}

impl FromIterator<Word> for Sum {
    fn from_iter<T: IntoIterator<Item = Word>>(iter: T) -> Self {
        let mut terms = iter.into_iter().collect::<Vec<_>>();
        terms.sort_unstable();
        let mut answer = Vec::with_capacity(terms.len());
        for term in terms {
            if answer.last() == Some(&term) {
                answer.pop();
            } else {
                answer.push(term);
            }
        }
        Self { terms: answer }
    }
}

impl IntoIterator for Sum {
    type Item = Word;
    type IntoIter = vec::IntoIter<Word>;

    fn into_iter(self) -> Self::IntoIter {
        self.terms.into_iter()
    }
}

impl<'a> IntoIterator for &'a Sum {
    type Item = &'a Word;
    type IntoIter = slice::Iter<'a, Word>;

    fn into_iter(self) -> Self::IntoIter {
        self.terms.iter()
    }
}
