# Performance TODO

Keep the Curtis reduction sequential and easy to verify. The displayed EHP
table stays odd-ending-only; multiplication may use the full retained complex.

- [ ] Add cutoff-aware Adem reduction.
- [ ] Cache only repeatedly used proper-subword normal forms.
- [ ] Precompute generator differentials and common Adem relations.
- [ ] Generate basis blocks directly by degree and filtration.
- [ ] Add Tangora's validated algebraic shortcuts.
- [ ] Record fixed-bound runtime and peak-memory benchmarks.
- [ ] Expand the checked `d^2 = 0` and reference-table ranges.
