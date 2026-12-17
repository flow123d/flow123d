# Project Overview

Flow123d simulator

## Build & Test Commands

## Coding Conventions

### Naming Rules
- **C++ class data members:** Must use `snake_case` with a trailing underscore (e.g., `cpp_data_member_`).
- **Python class data members:** Must use `snake_case` without leading or trailing underscores (e.g., `py_data_member`).

### General Guidelines
- Keep changes focused and minimal; avoid unrelated refactoring.
- Run relevant tests after modifying code to verify your changes.
- Missing facts mark as `TODO`.

## Boundaries

- Do not modify existing tests in the subdirectories of the `tests/` directory
.