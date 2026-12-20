# Issues

Bug reports and feature requests go through GitHub Issues on this
repository. This page says what an issue holds so that it can be acted on
without a second round of questions. An issue asks for one thing: one
defect fixed, or one capability added.

## The title

One line, in Keplearn's terms, the way a CHANGELOG entry would put it:
what goes wrong, or what a user can do afterwards.

```
A copied column hides the law
A law with two exponential terms is found
```

## A bug report

The body has three parts, in this order.

**What happens.** The command, its exit status and its message, the
verdict and the answer it gave, and the `stopped_by` field. Quote the
output exactly, in a code block. A crash exits 101 and prints a panic
message on stderr; paste it whole, with the output of `keplearn
--version`.

**What should happen.** The law the table was made from or measured
under, a sentence of [the reference](docs/reference.md) the output
contradicts, or another run that disagrees (the same table with a column
removed, or on an earlier release). "It looked wrong" is a lead and can
be said as one; say so rather than presenting it as a finding.

**To reproduce.** The smallest table that shows it and the exact command.
A table of a few dozen rows goes inline as a code block; a larger one is
attached as a `.tsv` or `.csv` file. A table from private work is not
attached; the report says it exists and gives the smallest table that
shows the same thing, made up or taken from public data.

```markdown
## What happens

    $ keplearn --target y < copy.csv
    keplearn: ...
    {"schema":"keplearn.result.v3", ... "verdict":"no law found","reason":"the search found no candidate form", ...}

Exit status 0. The answer is the constant 32.73, r2 0.

## What should happen

The table is y = lam*temp to four decimals. With the column lam2 (a copy
of lam) removed, the same command gives the law lam*temp, r2 0.9999999999.

## To reproduce

copy.csv inline below, version 2.1.2 on Linux x86_64.
```

## A feature request

Say what a user could do after the change that they cannot do now, and
how one would know the feature is right: the tables with known laws that
would prove it. A known law is a closed form the table was generated
from, or a published physical law with the data it was measured on. A
table that would use the feature, with the law it should give, helps
more than a description.

```markdown
## What a user could do

Find a law that is a sum of two exponentials, such as a two-compartment
drug clearance.

## Known answers

c = 3*exp(-0.5*t) + 1.2*exp(-0.05*t), sampled at 40 times, gives that law.

## A table that would use it

    t	c
    0.0	4.2
    0.5	3.507
    ...
```

## Labels

The label says what kind of change the issue asks for, and the kind sets
the version that ships it. With more than one label the largest bump wins.

| Label | The next version is | For |
|---|---|---|
| `bug` (or none) | the next patch (`2.1.3` to `2.1.4`) | a defect, a message, a doc: behaviour already promised |
| `enhancement` | the next minor (`2.1.3` to `2.2.0`) | a new kind of law, option, output field or input format |
| `breaking` | the next major (`2.1.3` to `3.0.0`) | a table and command that worked on the last release read differently, or a flag or output field changes meaning |
| `question` | no version | how to prepare a table or read an answer; the answer often becomes a section of the reference |
| `false-law` | the next patch, as `bug` gives; it sets no version by itself | a `law` verdict whose answer is not the table's law |

`breaking` is rare: a table and command that worked on the last release
give an answer in the same schema, `keplearn.result.v3`, with every field
meaning what it meant.

## What happens next

An issue is read, and either taken as written, narrowed to what can be
shown, or answered with a question. A defect that is confirmed becomes a
test case first, one that fails on the release it was reported against;
the fix lands with it, and the release that carries it names the issue in
its CHANGELOG section. A capability enters the same way, through tables
with known laws. An issue stays open until its release ships.

## What an issue is not

- A question about how to prepare a table or read an answer. Ask it as
  an issue labelled `question`, with the table; the answer often becomes
  a section of [the reference](docs/reference.md).
- A list of several things. One issue per defect or capability, so each
  can be closed by one change.
- A design. An issue says what and why; how is worked out in the change.
