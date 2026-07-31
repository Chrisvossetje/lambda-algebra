use std::{
    collections::hash_map::DefaultHasher,
    hash::{Hash, Hasher},
};

use lambda_algebra::{Word, MAX_ADAMS_FILTRATION};

#[test]
fn word_uses_inline_byte_storage() {
    assert_eq!(
        std::mem::size_of::<Word>(),
        MAX_ADAMS_FILTRATION + std::mem::size_of::<u8>()
    );
    let mut word = Word::new();
    for _ in 0..MAX_ADAMS_FILTRATION {
        word.push(0);
    }
    assert_eq!(word.len(), MAX_ADAMS_FILTRATION);
}

#[test]
fn inactive_storage_does_not_affect_word_traits() {
    let mut with_stale_tail = Word::from_slice(&[1, 2]);
    assert_eq!(with_stale_tail.pop(), Some(2));
    let canonical = Word::from_slice(&[1]);

    assert_eq!(with_stale_tail, canonical);
    assert_eq!(with_stale_tail.cmp(&canonical), std::cmp::Ordering::Equal);

    let hash = |word: Word| {
        let mut hasher = DefaultHasher::new();
        word.hash(&mut hasher);
        hasher.finish()
    };
    assert_eq!(hash(with_stale_tail), hash(canonical));
}

#[test]
fn word_reports_its_adams_bigrading() {
    let word = Word::from_slice(&[7, 3, 1]);

    assert_eq!(word.filtration(), 3);
    assert_eq!(word.internal_degree(), 14);
    assert_eq!(word.stem(), 11);
    assert_eq!(word.internal_degree(), word.stem() + word.filtration());
}
