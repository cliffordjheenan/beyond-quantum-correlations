# Release v1.2

v1.2 revises one paper and adds the reading editions of the other four. The code of v1.0, its run logs and the other four papers' `paper.pdf` are as they were.

## Changed

- **`papers/pr-box-cost/`**, "The relative-entropy cost of a Popescu–Rohrlich box in pilot-wave theory", revised 23 December 2026, both editions.
  - A paragraph in "Scope": the cost belongs to the guidance law as well as to the quantum predictions. A law with the same predictions gives
    ln(4 - 2 sqrt 2), about 0.158 nats, at the settings where the standard law gives (ln 2)/2, about 0.347.
  - One sentence in the abstract saying the values are those of the standard guidance law; one reference (Deotto and Ghirardi 1998); the disclosure and the dateline.
  - No earlier number changes.

## Added

- `compute/checks/other_law_turn.py` and `runs/2026-12-23-other-law-turn.log`: the check behind that paragraph (Python with numpy). `claims.md`: C37.
- `paper-macmillan.pdf` for the other four papers: reading editions, the same text as each `paper.pdf`, which stays the paper of record.

The other four papers also compute with the standard guidance law and do not yet say so.
