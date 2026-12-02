# Use of AI

This study was made with Claude, Anthropic's AI model, working in Claude Code under the author's direction. The work of
December 2026 (the checks run then, the attack on each paper, the reference check and this release) was done with the
model Claude Opus 5.5.

**The author** set the question and its direction, and decides what is published.

**Claude** wrote the code and ran the computations; wrote the derivations and the Lean proofs; searched the
literature; drafted the papers; and ran the referee checks in `review/`. The author delegated to Claude the acceptance
of each claim's statement: an entry in `claims.md` accepted this way says so ("Claude, on the author's delegation").
Eight entries (C9, C15, C16, C17, C27, C30, C31, C36) say they were accepted by "the author's other session": that is
a second Claude session, through which the author directs the work, accepting on the same delegation. The same
assistant produced the work and checked it, so a referee check here is not an independent review.

**What makes it checkable.** Every claim in `claims.md` carries a status and names its evidence: a Lean theorem
checked by the computer, a test with the full output of its run in `runs/`, or a derivation written out. A `stated`
claim has not been re-examined. Each test states the criterion declared before its run and a control that must fail.

**Responsibility** for the correctness of the arguments and results, and for the completeness and accuracy of the
citations, rests with the author. No automated system is credited as an author. Each paper carries the same statement
in its section "Tool and computational resource disclosure".
