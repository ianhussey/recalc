# Notes for coding agents (and people) working on recalc

`recalc` is an R package that recalculates statistical results from
reported summary and test statistics, to check whether they agree. A
wrong `inconsistent` verdict can lead to an unfounded accusation, so
avoiding false positives comes before speed, detection rate and
convenience.

## The rules behind the verdicts

[`vignettes/articles/decision-rules.Rmd`](https://ianhussey.github.io/recalc/vignettes/articles/decision-rules.Rmd)
says how recalc decides: which choices are first tier, what it means
when the user sets an argument, what never clears a value, and how rows
from one source are compared. Read it before you change a check, and
change it in the same pull request if a rule changes.

## Before a bug review, or a change to any calculation

Read the [error checklist for forensic
packages](https://github.com/ianhussey/port/blob/main/dev/forensic-error-checklist.md)
([plain
text](https://raw.githubusercontent.com/ianhussey/port/main/dev/forensic-error-checklist.md))
and go through its sections one by one. It is shared by several packages
and kept in the port repository, so do not copy it here. If you cannot
open it, say so.

In a review, report for each section what you checked and what you
found, including “nothing found”. Reproduce a suspected bug with a small
example before reporting it.

After fixing a bug:

1.  Add a regression test that fails without the fix.
2.  If the bug is of a kind the checklist does not cover, propose adding
    it there, in port.
