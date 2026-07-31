use crate::{Word, MAX_ADAMS_FILTRATION};

pub(crate) fn odd_ending(word: &[u8]) -> bool {
    word.last().is_some_and(|entry| entry % 2 == 1)
}

fn can_append(prefix: &Word, entry: u32) -> bool {
    prefix
        .last()
        .is_none_or(|&previous| entry <= 2 * u32::from(previous))
}

fn extend_basis(
    prefix: &mut Word,
    remaining_degree: u32,
    max_filtration: usize,
    words: &mut Vec<Word>,
) {
    if remaining_degree == 0 {
        if odd_ending(prefix) {
            words.push(*prefix);
        }
        return;
    }
    if prefix.len() == max_filtration {
        return;
    }

    // These words must end in an odd entry. An admissible word containing a
    // zero can only have zeros after it, so every entry generated here is positive.
    for entry in 1..remaining_degree {
        if can_append(prefix, entry) {
            prefix.push(entry as u8);
            extend_basis(prefix, remaining_degree - entry - 1, max_filtration, words);
            prefix.pop();
        }
    }
}

pub(crate) fn compute_basis(degree: u32, max_filtration: usize) -> Vec<Word> {
    assert!(
        degree <= u32::from(u8::MAX) + 1,
        "degree exceeds u8 word-entry limit 256"
    );

    let mut words = Vec::new();
    extend_basis(&mut Word::new(), degree, max_filtration, &mut words);
    words.sort_unstable();
    words
}

pub fn basis(degree: u32) -> Vec<Word> {
    compute_basis(degree, MAX_ADAMS_FILTRATION)
}
