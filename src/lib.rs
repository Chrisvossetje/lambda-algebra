use std::collections::HashMap;

mod basis;
mod curtis;
mod export;
mod multiplication;
mod sum;
mod word;

pub use basis::basis;
pub(crate) use curtis::ChainBlock;
pub use curtis::{algebraic_ehp, CurtisComputation, CurtisTable, Survivor, Tag};
pub use export::{format_table, format_unstable_multiplication_files, format_word, write_outputs};
pub use multiplication::{
    Homology, HomologyClass, Product, SphereMultiplicationTable, UnstableMultiplicationTable,
};
pub use sum::Sum;
pub use word::{Word, MAX_ADAMS_FILTRATION};

pub use crate::word::MAX_DEGREE;

pub fn admissible(word: &[u8]) -> bool {
    word.windows(2)
        .all(|pair| 2 * u16::from(pair[0]) >= u16::from(pair[1]))
}

fn odd_binomial(n: u16, k: u16) -> bool {
    k & !n == 0
}

fn reduce_cached(word: Word, cache: &mut HashMap<Word, Sum>) -> Sum {
    if let Some(answer) = cache.get(&word) {
        return answer.clone();
    }
    let Some(place) = word
        .windows(2)
        .position(|pair| 2 * u16::from(pair[0]) < u16::from(pair[1]))
    else {
        return Sum::singleton(word);
    };

    let s = u16::from(word[place]);
    let r = u16::from(word[place + 1]) - 2 * s - 1;
    let mut answer = Sum::new();
    for i in 0..=((r.saturating_sub(1)) / 2) {
        if r > 0 && odd_binomial(r - 1 - i, i) {
            let mut term = word;
            term[place] = (r + s - i) as u8;
            term[place + 1] = (2 * s + i + 1) as u8;
            answer.xor_assign(&reduce_cached(term, cache));
        }
    }
    cache.insert(word, answer.clone());
    answer
}

pub fn reduce(word: &[u8]) -> Sum {
    reduce_cached(Word::from_slice(word), &mut HashMap::new())
}

pub fn differential(word: &[u8]) -> Sum {
    let mut answer = Sum::new();
    let mut cache = HashMap::new();
    for (place, &n) in word.iter().enumerate() {
        for r in 1..=n {
            if odd_binomial(u16::from(n - r), u16::from(r)) {
                assert!(
                    word.len() < MAX_ADAMS_FILTRATION,
                    "differential exceeds maximum Adams filtration {MAX_ADAMS_FILTRATION}"
                );
                let mut term = Word::new();
                term.extend_from_slice(&word[..place]);
                term.push(n - r);
                term.push(r - 1);
                term.extend_from_slice(&word[place + 1..]);
                answer.xor_assign(&reduce_cached(term, &mut cache));
            }
        }
    }
    answer
}
