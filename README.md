# lambda-algebra

A dependency-free Rust implementation of the mod-2 lambda algebra for
computing the odd-ending algebraic EHP table and its unstable multiplication
structure.

The Curtis reduction is sequential. It retains the full chain representatives
needed for multiplication, but the public EHP table contains only odd-ending
entries and omits common-initial inherited tags.

Run with a stem cutoff:

```sh
cargo run --release -- 18
```

Or resolve every bidegree through an internal-degree cutoff:

```sh
cargo run --release -- 18 --degree
```

Each run writes:

- `basis.txt`, the odd-ending algebraic EHP table;
- `multiplication/sphere-N.tsv`, unstable composition tables for target
  spheres through the numerical bound.

Stem mode uses the finite slice `s <= floor(q / 2) + 2`, together with the
adjacent chain groups needed to determine edge tags and products. Degree mode
retains every chain group through the requested internal degree. There is no
parallel or full-table output mode.

For `#(r1 ... rn)`, internal degree is `sum(r_i + 1)`, Adams filtration is the
word length, and stem is `sum(r_i)`. Fixed inline word storage supports stem
mode through 55 and degree mode through 30.

Run the checks with:

```sh
cargo test
```
