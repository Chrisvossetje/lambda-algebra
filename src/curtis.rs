use std::collections::HashMap;

use crate::{
    basis::{compute_basis, odd_ending},
    differential, Homology, Sum, UnstableMultiplicationTable, Word, MAX_ADAMS_FILTRATION,
    MAX_DEGREE,
};

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Tag {
    pub target: Word,
    pub source: Word,
    pub target_extra_terms: usize,
    pub source_extra_terms: usize,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Survivor {
    pub word: Word,
    pub extra_terms: usize,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct CurtisTable {
    pub tags: Vec<Tag>,
    pub survivors: Vec<Survivor>,
}

pub(crate) struct Boundary {
    pub source: Word,
    pub boundary: Sum,
}

pub(crate) struct Cycle {
    pub label: Word,
    pub cycle: Sum,
}

pub(crate) struct ChainBlock {
    pub boundaries: HashMap<Word, Boundary>,
    pub cycles: Vec<Cycle>,
}

struct Pivot {
    source: Word,
    boundary: Sum,
    source_indices: Vec<usize>,
}

struct PendingCycle {
    label: Word,
    source_indices: Vec<usize>,
}

enum ReducedSource {
    Boundary { lead: Word, pivot: Pivot },
    Cycle(PendingCycle),
}

#[derive(Clone, Copy)]
struct StemCutoff {
    max_stem: u32,
}

impl StemCutoff {
    fn max_filtration(stem: u32) -> u32 {
        stem / 2 + 2
    }

    fn contains(self, stem: u32, filtration: u32) -> bool {
        stem <= self.max_stem && filtration <= Self::max_filtration(stem)
    }

    fn needs_chain_group(self, stem: u32, filtration: u32) -> bool {
        self.contains(stem, filtration)
            || (filtration > 0 && self.contains(stem + 1, filtration - 1))
            || (stem > 0 && self.contains(stem - 1, filtration + 1))
    }

    fn needs_sources(self, stem: u32, filtration: u32) -> bool {
        self.contains(stem, filtration) || (stem > 0 && self.contains(stem - 1, filtration + 1))
    }
}

fn xor_indices(left: &mut Vec<usize>, right: &[usize]) {
    let old_left = std::mem::take(left);
    let mut merged = Vec::with_capacity(old_left.len() + right.len());
    let mut old_left = old_left.into_iter().peekable();
    let mut right = right.iter().copied().peekable();

    while let (Some(a), Some(b)) = (old_left.peek(), right.peek()) {
        match a.cmp(b) {
            std::cmp::Ordering::Less => merged.push(old_left.next().unwrap()),
            std::cmp::Ordering::Greater => merged.push(right.next().unwrap()),
            std::cmp::Ordering::Equal => {
                old_left.next();
                right.next();
            }
        }
    }
    merged.extend(old_left);
    merged.extend(right);
    *left = merged;
}

fn maximum_filtration(degree: u32, cutoff: Option<StemCutoff>) -> usize {
    let Some(cutoff) = cutoff else {
        return MAX_ADAMS_FILTRATION;
    };

    (1..=degree.min(MAX_ADAMS_FILTRATION as u32))
        .filter(|&filtration| cutoff.needs_chain_group(degree - filtration, filtration))
        .max()
        .unwrap_or(0) as usize
}

fn basis_by_filtration(
    degree: u32,
    max_filtration: usize,
    cutoff: Option<StemCutoff>,
) -> Vec<Vec<Word>> {
    let mut groups = vec![Vec::new(); max_filtration + 2];
    for word in compute_basis(degree, max_filtration) {
        if cutoff.is_none_or(|cutoff| cutoff.needs_chain_group(word.stem(), word.filtration())) {
            groups[word.len()].push(word);
        }
    }
    groups
}

fn reduce_source(
    source_index: usize,
    source: Word,
    pivots: &HashMap<Word, Pivot>,
) -> ReducedSource {
    let mut boundary = differential(&source);
    let mut source_indices = vec![source_index];

    while let Some(&lead) = boundary.last() {
        let Some(old_pivot) = pivots.get(&lead) else {
            return ReducedSource::Boundary {
                lead,
                pivot: Pivot {
                    source,
                    boundary,
                    source_indices,
                },
            };
        };
        boundary.xor_assign(&old_pivot.boundary);
        xor_indices(&mut source_indices, &old_pivot.source_indices);
    }

    ReducedSource::Cycle(PendingCycle {
        label: source,
        source_indices,
    })
}

fn record_tag(table: &mut CurtisTable, cutoff: Option<StemCutoff>, lead: Word, pivot: &Pivot) {
    let target_is_visible =
        cutoff.is_none_or(|cutoff| cutoff.contains(lead.stem(), lead.filtration()));
    if target_is_visible && odd_ending(&lead) && lead.first() != pivot.source.first() {
        table.tags.push(Tag {
            target: lead,
            source: pivot.source,
            target_extra_terms: pivot.boundary.len() - 1,
            source_extra_terms: pivot.source_indices.len() - 1,
        });
    }
}

fn reduce_filtration(
    degree: u32,
    filtration: usize,
    sources: &[Word],
    target_pivots: &mut HashMap<Word, Pivot>,
    cycles: &mut Vec<PendingCycle>,
    cutoff: Option<StemCutoff>,
    table: &mut CurtisTable,
) {
    if cutoff
        .is_some_and(|cutoff| !cutoff.needs_sources(degree - filtration as u32, filtration as u32))
    {
        return;
    }

    for (source_index, &source) in sources.iter().enumerate() {
        match reduce_source(source_index, source, target_pivots) {
            ReducedSource::Boundary { lead, pivot } => {
                record_tag(table, cutoff, lead, &pivot);
                target_pivots.insert(lead, pivot);
            }
            ReducedSource::Cycle(cycle) => cycles.push(cycle),
        }
    }
}

fn completed_cycles(sources: &[Word], cycles: Vec<PendingCycle>) -> Vec<Cycle> {
    cycles
        .into_iter()
        .map(|cycle| Cycle {
            label: cycle.label,
            cycle: cycle
                .source_indices
                .into_iter()
                .map(|index| sources[index])
                .collect(),
        })
        .collect()
}

fn record_survivors(table: &mut CurtisTable, block: &ChainBlock, cutoff: Option<StemCutoff>) {
    table.survivors.extend(
        block
            .cycles
            .iter()
            .filter(|cycle| !block.boundaries.contains_key(&cycle.label))
            .filter(|cycle| odd_ending(&cycle.label))
            .filter(|cycle| {
                cutoff.is_none_or(|cutoff| {
                    cutoff.contains(cycle.label.stem(), cycle.label.filtration())
                })
            })
            .map(|cycle| Survivor {
                word: cycle.label,
                extra_terms: cycle.cycle.len() - 1,
            }),
    );
}

fn reduce_degree(
    degree: u32,
    cutoff: Option<StemCutoff>,
    table: &mut CurtisTable,
) -> Vec<(u32, ChainBlock)> {
    let max_filtration = maximum_filtration(degree, cutoff);
    let basis = basis_by_filtration(degree, max_filtration, cutoff);
    let mut pivots: Vec<HashMap<Word, Pivot>> =
        (0..max_filtration + 2).map(|_| HashMap::new()).collect();
    let mut cycles: Vec<Vec<PendingCycle>> = (0..max_filtration + 2).map(|_| Vec::new()).collect();

    for filtration in 1..=max_filtration {
        reduce_filtration(
            degree,
            filtration,
            &basis[filtration],
            &mut pivots[filtration + 1],
            &mut cycles[filtration],
            cutoff,
            table,
        );
    }

    (1..=max_filtration)
        .map(|filtration| {
            let boundaries = std::mem::take(&mut pivots[filtration])
                .into_iter()
                .map(|(lead, pivot)| {
                    (
                        lead,
                        Boundary {
                            source: pivot.source,
                            boundary: pivot.boundary,
                        },
                    )
                })
                .collect();
            let cycles =
                completed_cycles(&basis[filtration], std::mem::take(&mut cycles[filtration]));
            let block = ChainBlock { boundaries, cycles };
            record_survivors(table, &block, cutoff);
            (filtration as u32, block)
        })
        .collect()
}

pub struct CurtisComputation {
    max_internal_degree: u32,
    cutoff: Option<StemCutoff>,
    table: CurtisTable,
    pub(crate) blocks: HashMap<(u32, u32), ChainBlock>,
}

impl CurtisComputation {
    pub fn through_stem(max_stem: u32) -> Self {
        assert!(
            max_stem <= MAX_DEGREE,
            "stem exceeds maximum algebraic EHP stem {MAX_DEGREE}"
        );
        let cutoff = StemCutoff { max_stem };
        compute_curtis(
            max_stem + StemCutoff::max_filtration(max_stem),
            Some(cutoff),
        )
    }

    pub fn through_degree(max_degree: u32) -> Self {
        assert!(
            max_degree <= MAX_DEGREE,
            "degree exceeds maximum full-complex degree {MAX_DEGREE}"
        );
        compute_curtis(max_degree, None)
    }

    pub fn max_internal_degree(&self) -> u32 {
        self.max_internal_degree
    }

    pub(crate) fn contains_bidegree(&self, degree: u32, filtration: u32) -> bool {
        let Some(stem) = degree.checked_sub(filtration) else {
            return false;
        };
        self.cutoff
            .is_none_or(|cutoff| cutoff.contains(stem, filtration))
    }

    pub fn table(&self) -> &CurtisTable {
        &self.table
    }

    pub fn homology(&self, sphere: u32) -> Homology {
        Homology::from_computation(self, sphere)
    }

    pub fn compose(&self, target_sphere: u32, left: &Word, right: &Word) -> Option<Sum> {
        let target = self.homology(target_sphere);
        let middle = self.homology(target_sphere.checked_add(left.stem())?);
        target.compose(target.class(left)?, middle.class(right)?)
    }

    pub fn unstable_multiplication_table(
        &self,
        max_target_sphere: u32,
        max_product_stem: Option<u32>,
    ) -> UnstableMultiplicationTable {
        UnstableMultiplicationTable::compute(self, max_target_sphere, max_product_stem)
    }
}

fn compute_curtis(max_degree: u32, cutoff: Option<StemCutoff>) -> CurtisComputation {
    let mut table = CurtisTable::default();
    let mut blocks = HashMap::new();

    for degree in 1..=max_degree {
        for (filtration, block) in reduce_degree(degree, cutoff, &mut table) {
            blocks.insert((degree, filtration), block);
        }
    }

    table
        .tags
        .sort_by_key(|tag| (tag.target.stem(), tag.target.len(), tag.target));
    table
        .survivors
        .sort_by_key(|cycle| (cycle.word.stem(), cycle.word.len(), cycle.word));

    CurtisComputation {
        max_internal_degree: max_degree,
        cutoff,
        table,
        blocks,
    }
}

pub fn algebraic_ehp(max_stem: u32) -> CurtisTable {
    CurtisComputation::through_stem(max_stem).table
}
