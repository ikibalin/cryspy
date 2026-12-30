# Security policy

## Supported versions

Fixes are made in the latest released minor version of CrysPy and in
`develop`. Install the latest version with `pip install --upgrade cryspy`.

## Reporting a vulnerability

Please do not open a public issue. Report the problem privately by e-mail
to the maintainer (the address in `pyproject.toml`), or through **Report a
vulnerability** on the [Security tab](https://github.com/ikibalin/cryspy/security)
of the repository when it is offered there. Give the CrysPy version, a
minimal file or script that shows the problem, and what it allows.

## What CrysPy trusts

CrysPy reads `.rcif` and `.cif` files as data. Formulas in them (for example
`_punishment_function`, constraints) are read by a parser of arithmetic
expressions, never by `eval`, and the data files of the package are not
pickled. A way to run code or to read and write files outside the paths a
procedure was given, by opening a file in CrysPy, is a vulnerability.
