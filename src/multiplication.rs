use std::collections::{BTreeMap, HashMap};

use crate::{reduce, ChainBlock, CurtisComputation, Sum, Word, MAX_ADAMS_FILTRATION};

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct HomologyClass {
    pub label: Word,
    pub cycle: Sum,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Product {
    Known(Sum),
    OutOfRange,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SphereMultiplicationTable {
    pub target_sphere: u32,
    pub middle_sphere: u32,
    pub rows: Vec<Word>,
    pub columns: Vec<Word>,
    pub cells: Vec<Vec<Product>>,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct UnstableMultiplicationTable {
    pub sections: Vec<SphereMultiplicationTable>,
}

#[derive(Default)]
struct Block {
    boundaries: HashMap<Word, Sum>,
    cycles: HashMap<Word, (Word, Sum)>,
}

pub struct Homology {
    sphere: u32,
    max_internal_degree: u32,
    classes: Vec<HomologyClass>,
    class_indices: HashMap<Word, usize>,
    blocks: HashMap<(u32, u32), Block>,
}

fn is_in_lambda(word: &Word, sphere: u32) -> bool {
    word.first().is_none_or(|&first| u32::from(first) < sphere)
}

fn is_h0_power(word: &Word) -> bool {
    !word.is_empty() && word.iter().all(|&entry| entry == 0)
}

fn is_higher_h0_power(word: &Word) -> bool {
    word.len() > 1 && is_h0_power(word)
}

fn append_zeros(mut word: Word, count: usize) -> Option<Word> {
    if word.len() + count > MAX_ADAMS_FILTRATION {
        return None;
    }
    for _ in 0..count {
        word.push(0);
    }
    Some(word)
}

/// Generate only the even-ending source rows needed to restore the zero-ended
/// factor of the full lambda algebra for multiplication.
fn even_ending_basis(degree: u32, filtration: u32) -> Vec<Word> {
    fn extend(prefix: &mut Word, remaining: u32, length: usize, words: &mut Vec<Word>) {
        if prefix.len() == length {
            if remaining == 0 && prefix.last().is_some_and(|entry| entry % 2 == 0) {
                words.push(*prefix);
            }
            return;
        }
        for next in 0..remaining {
            if prefix
                .last()
                .is_none_or(|&previous| next <= 2 * u32::from(previous))
            {
                prefix.push(next as u8);
                extend(prefix, remaining - next - 1, length, words);
                prefix.pop();
            }
        }
    }

    let Ok(length) = usize::try_from(filtration) else {
        return Vec::new();
    };
    if length == 0 || length > MAX_ADAMS_FILTRATION || degree < filtration {
        return Vec::new();
    }
    let mut words = Vec::new();
    extend(&mut Word::new(), degree, length, &mut words);
    words.sort_unstable();
    words
}

fn chain_product(left: &Sum, right: &Sum) -> Option<Sum> {
    let mut answer = Sum::new();
    for a in left {
        for b in right {
            if a.len() + b.len() > MAX_ADAMS_FILTRATION {
                return None;
            }
            let mut word = *a;
            word.extend_from_slice(b);
            answer.xor_assign(&reduce(&word));
        }
    }
    Some(answer)
}

impl Homology {
    pub(crate) fn from_computation(computation: &CurtisComputation, sphere: u32) -> Self {
        let mut blocks = HashMap::new();
        for (&bidegree, reduction) in &computation.blocks {
            if !computation.contains_bidegree(bidegree.0, bidegree.1) {
                continue;
            }
            blocks.insert(bidegree, odd_block_at_sphere(reduction, sphere));
        }

        restore_zero_ended_factors(&mut blocks, sphere);
        let mut classes = blocks
            .values()
            .flat_map(|block| block.cycles.values())
            .map(|(label, cycle)| HomologyClass {
                label: *label,
                cycle: cycle.clone(),
            })
            .collect::<Vec<_>>();
        classes.sort_by_key(|class| (class.label.stem(), class.label.filtration(), class.label));
        classes.dedup_by_key(|class| class.label);
        let class_indices = classes
            .iter()
            .enumerate()
            .map(|(index, class)| (class.label, index))
            .collect();
        Self {
            sphere,
            max_internal_degree: computation.max_internal_degree(),
            classes,
            class_indices,
            blocks,
        }
    }

    pub fn sphere(&self) -> u32 {
        self.sphere
    }

    pub fn classes(&self) -> &[HomologyClass] {
        &self.classes
    }

    pub fn class(&self, label: &Word) -> Option<&HomologyClass> {
        self.class_indices
            .get(label)
            .map(|&index| &self.classes[index])
    }

    pub fn compose(&self, left: &HomologyClass, right: &HomologyClass) -> Option<Sum> {
        let degree = left
            .label
            .internal_degree()
            .checked_add(right.label.internal_degree())?;
        if degree > self.max_internal_degree {
            return None;
        }
        let filtration = left
            .label
            .filtration()
            .checked_add(right.label.filtration())?;
        self.project(
            degree,
            filtration,
            chain_product(&left.cycle, &right.cycle)?,
        )
    }

    fn project(&self, degree: u32, filtration: u32, mut cycle: Sum) -> Option<Sum> {
        if cycle.is_empty() {
            return Some(Sum::new());
        }
        let block = self.blocks.get(&(degree, filtration))?;
        let mut answer = Sum::new();
        while let Some(&lead) = cycle.last() {
            if let Some(boundary) = block.boundaries.get(&lead) {
                cycle.xor_assign(boundary);
            } else {
                let (label, representative) = block.cycles.get(&lead)?;
                answer.toggle(*label);
                cycle.xor_assign(representative);
            }
        }
        Some(answer)
    }
}

fn odd_block_at_sphere(reduction: &ChainBlock, sphere: u32) -> Block {
    let boundaries = reduction
        .boundaries
        .iter()
        .filter(|(_, boundary)| is_in_lambda(&boundary.source, sphere))
        .map(|(&lead, boundary)| (lead, boundary.boundary.clone()))
        .collect::<HashMap<_, _>>();
    let mut cycles = reduction
        .cycles
        .iter()
        .filter(|cycle| is_in_lambda(&cycle.label, sphere))
        .filter_map(|cycle| {
            let lead = *cycle.cycle.last()?;
            (!boundaries.contains_key(&lead)).then(|| (lead, (cycle.label, cycle.cycle.clone())))
        })
        .collect::<HashMap<_, _>>();

    for (&lead, boundary) in &reduction.boundaries {
        if is_in_lambda(&lead, sphere) && !is_in_lambda(&boundary.source, sphere) {
            cycles
                .entry(lead)
                .or_insert_with(|| (lead, boundary.boundary.clone()));
        }
    }
    Block { boundaries, cycles }
}

fn insert_row(block: &mut HashMap<Word, Sum>, mut row: Sum) {
    while let Some(&lead) = row.last() {
        let Some(old) = block.get(&lead) else {
            block.insert(lead, row);
            return;
        };
        row.xor_assign(old);
    }
}

fn reduce_row(block: &HashMap<Word, Sum>, row: &mut Sum) {
    while let Some(&lead) = row.last() {
        let Some(old) = block.get(&lead) else {
            return;
        };
        row.xor_assign(old);
    }
}

fn restore_zero_ended_factors(blocks: &mut HashMap<(u32, u32), Block>, sphere: u32) {
    let odd_cycles = blocks
        .iter()
        .flat_map(|(&(degree, filtration), block)| {
            block
                .cycles
                .values()
                .cloned()
                .map(move |cycle| (degree, filtration, cycle))
        })
        .collect::<Vec<_>>();
    let bidegrees = blocks.keys().copied().collect::<Vec<_>>();

    for (degree, filtration) in bidegrees {
        let block = blocks.get_mut(&(degree, filtration)).unwrap();
        let mut boundaries = block.boundaries.clone();
        if filtration > 0 {
            for source in even_ending_basis(degree, filtration - 1)
                .into_iter()
                .filter(|source| is_in_lambda(source, sphere))
            {
                insert_row(&mut boundaries, crate::differential(&source));
            }
        }

        let mut candidates = block.cycles.values().cloned().collect::<Vec<_>>();
        for &(base_degree, base_filtration, (label, ref cycle)) in &odd_cycles {
            let Some(zero_count) = filtration.checked_sub(base_filtration) else {
                continue;
            };
            if zero_count == 0 || base_degree + zero_count != degree {
                continue;
            }
            let Ok(zero_count) = usize::try_from(zero_count) else {
                continue;
            };
            let Some(label) = append_zeros(label, zero_count) else {
                continue;
            };
            let cycle = cycle
                .iter()
                .filter_map(|term| append_zeros(*term, zero_count))
                .collect::<Sum>();
            candidates.push((label, cycle));
        }
        if sphere > 0 && degree == filtration && filtration > 0 {
            let label = append_zeros(Word::new(), filtration as usize).unwrap();
            candidates.push((label, Sum::singleton(label)));
        }
        candidates.sort_by_key(|(label, _)| *label);
        candidates.dedup_by_key(|(label, _)| *label);

        let mut cycle_rows = HashMap::new();
        let mut cycles = HashMap::new();
        for (label, mut cycle) in candidates {
            reduce_row(&boundaries, &mut cycle);
            reduce_row(&cycle_rows, &mut cycle);
            if let Some(&lead) = cycle.last() {
                cycle_rows.insert(lead, cycle.clone());
                cycles.insert(lead, (label, cycle));
            }
        }
        block.boundaries = boundaries;
        block.cycles = cycles;
    }
}

fn insert_product(
    pivots: &mut HashMap<(u32, u32), HashMap<Word, Sum>>,
    degree: u32,
    filtration: u32,
    mut row: Sum,
) {
    let block = pivots.entry((degree, filtration)).or_default();
    while let Some(&lead) = row.last() {
        let Some(old) = block.get(&lead) else {
            block.insert(lead, row);
            break;
        };
        row.xor_assign(old);
    }
}

fn indecomposable_labels(
    classes: &[HomologyClass],
    pivots: &HashMap<(u32, u32), HashMap<Word, Sum>>,
) -> Vec<Word> {
    classes
        .iter()
        .map(|class| class.label)
        .filter(|label| {
            !pivots
                .get(&(label.internal_degree(), label.filtration()))
                .is_some_and(|block| block.contains_key(label))
        })
        .collect()
}

fn unstable_indecomposables(
    target: &Homology,
    homologies: &[Homology],
    max_product_stem: Option<u32>,
) -> Vec<Word> {
    let mut pivots = HashMap::<(u32, u32), HashMap<Word, Sum>>::new();
    for outer in &target.classes {
        if max_product_stem.is_some_and(|cutoff| outer.label.stem() > cutoff) {
            continue;
        }
        let middle = target.sphere + outer.label.stem();
        let inner_homology = &homologies[middle as usize];
        for inner in &inner_homology.classes {
            if max_product_stem
                .is_some_and(|cutoff| outer.label.stem() + inner.label.stem() > cutoff)
            {
                continue;
            }
            let Some(row) = target.compose(outer, inner) else {
                continue;
            };
            insert_product(
                &mut pivots,
                outer.label.internal_degree() + inner.label.internal_degree(),
                outer.label.filtration() + inner.label.filtration(),
                row,
            );
        }
    }
    indecomposable_labels(&target.classes, &pivots)
}

impl UnstableMultiplicationTable {
    pub(crate) fn compute(
        computation: &CurtisComputation,
        max_target_sphere: u32,
        max_product_stem: Option<u32>,
    ) -> Self {
        if max_target_sphere == 0 {
            return Self::default();
        }
        let max_class_stem = max_product_stem.unwrap_or(computation.max_internal_degree());
        let max_sphere = max_target_sphere
            .checked_add(max_class_stem)
            .expect("sphere cutoff overflowed");
        let homologies = (0..=max_sphere)
            .map(|sphere| computation.homology(sphere))
            .collect::<Vec<_>>();
        let mut sections = Vec::new();

        for target in 1..=max_target_sphere {
            let target_homology = &homologies[target as usize];
            let mut row_labels =
                unstable_indecomposables(target_homology, &homologies, max_product_stem);
            row_labels.extend(
                target_homology
                    .classes
                    .iter()
                    .map(|class| class.label)
                    .filter(is_h0_power),
            );
            row_labels.sort_by_key(|label| (label.stem(), label.filtration(), *label));
            row_labels.dedup();

            let mut rows_by_middle = BTreeMap::<u32, Vec<Word>>::new();
            for label in row_labels {
                if max_product_stem.is_none_or(|cutoff| label.stem() <= cutoff) {
                    rows_by_middle
                        .entry(target + label.stem())
                        .or_default()
                        .push(label);
                }
            }

            for (middle, rows) in rows_by_middle {
                let middle_homology = &homologies[middle as usize];
                let columns = middle_homology
                    .classes
                    .iter()
                    .map(|class| class.label)
                    .filter(|label| max_product_stem.is_none_or(|cutoff| label.stem() <= cutoff))
                    .collect::<Vec<_>>();
                let cells = rows
                    .iter()
                    .map(|left| {
                        let left = target_homology.class(left).unwrap();
                        columns
                            .iter()
                            .map(|right| {
                                if max_product_stem
                                    .is_some_and(|cutoff| left.label.stem() + right.stem() > cutoff)
                                {
                                    return Product::OutOfRange;
                                }
                                let right = middle_homology.class(right).unwrap();
                                target_homology
                                    .compose(left, right)
                                    .map_or(Product::OutOfRange, Product::Known)
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>();
                let (rows, cells): (Vec<_>, Vec<_>) = rows
                    .into_iter()
                    .zip(cells)
                    .filter(|(row, cells)| {
                        !is_higher_h0_power(row)
                            || columns.iter().zip(cells).any(|(column, product)| {
                                column.stem() > 0
                                    && matches!(product, Product::Known(sum) if !sum.is_empty())
                            })
                    })
                    .unzip();
                if rows.is_empty() {
                    continue;
                }
                sections.push(SphereMultiplicationTable {
                    target_sphere: target,
                    middle_sphere: middle,
                    rows,
                    columns,
                    cells,
                });
            }
        }
        Self { sections }
    }
}
