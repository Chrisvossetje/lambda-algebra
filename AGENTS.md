# Repository guidance

- Whenever you implement code, launch a subagent which reviews this code and applies possible changes from this review. 
- Keep tests out of production modules. Put them in focused files under
  `tests/`, grouped by the behavior or public API they cover.
- Keep the `Word` type and its implementations in `src/word.rs`; re-export its
  public API from `src/lib.rs`.
