# Contributors

This file says **who did what**, precisely, rather than listing names.

## Kévin

Direction of the work and decisions. Set the goals and the scope, chose the questions, decided at each
step what was pursued or dropped, and **alone took the decision to make this work public**. The
constraints that shape the whole repository come from Kévin: public data only, reproducibility first, no
clinical conclusion, a negative result gets published.

## Claude (Anthropic) — AI assistant

Wrote the code, ran the computations, and wrote the pre-registrations, the reports and this
documentation, under Kévin's direction and with Kévin's approval at each step. The model version is given
in the `Co-Authored-By` line of the commit messages.

**This is not a person, and the consequences are better written down than implied:**

- An AI **cannot take responsibility** for scientific work. Responsibility for the content of this
  repository is entirely Kévin's.
- Most journals and preprint servers (ICMJE, bioRxiv) **do not accept an AI as an author**. For a formal
  submission, this contribution must go in the acknowledgements or a "Contributions" section, not in the
  author list. `CITATION.cff` says so too.
- **All adversarial reviews in this repository were done by other instances of Claude.** This is the most
  serious limitation of this work, and it is not technical: a reviewer who shares the author's
  blind spots will not find them. An external human review remains to be done.

## What this means for a reader

Nothing for the figures: anyone who runs the scripts can reproduce them, and the reports are checked
against `results/`. But if you want to know whom to address an objection to, it is Kévin; and
if you wonder whether a human checked this reasoning from end to end, the honest answer is: Kévin directed
and approved it, but did not rewrite it.
