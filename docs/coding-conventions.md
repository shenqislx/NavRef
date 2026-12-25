# Naming Convention and Coding Style

Status: accepted design v0.5. Chronos, Atlas, Oracle, Mnemosyne, and Penelope are adopted names. Other glossary entries remain proposals until their modules exist.

## 1. Naming philosophy

NavRef welcomes expressive, memorable names drawn from literature and mythology. The proposed theme is the Odyssey and related classical Greek literature/mythology: navigation, time, memory, observation and the return to a reference destination. Do not force a literary name onto every symbol or introduce a metaphor without a clear relationship to the responsibility. There is no prescribed identifier-length limit.

Use expressive names primarily for cohesive components, internal workflow objects and meaningful domain concepts. Combine a thematic name with a descriptive suffix where it improves discoverability (e.g., ChronosClockMapper). Mathematical symbols, physical quantities, protocol fields, units, frames, algorithm names, public interchange schemas and CLI commands should retain clear technical semantics. Expressive local variable names are welcome where their meanings are evident; do not sacrifice precision in numerical code.

Keep one canonical name per concept, distinguish similarly named roles, and document non-obvious names in the glossary below. Do not use candidate names as empty directories, placeholder classes or needless wrappers. Avoid names easily confused with dependency APIs. Check naming conflicts and any relevant trademark concerns before public branding; literary references do not establish name availability.

## 2. Candidate glossary

| Name | Potential responsibility | Metaphor |
| --- | --- | --- |
| Odyssey | Navigation pipeline / run orchestration | Journey |
| Chronos | Clock mapping and time synchronization | Time |
| Hermes | Measurement timeline / event scheduling | Messenger |
| Atlas | Coordinate and frame transformations | Earth and reference |
| Ariadne | Semantic state identities and mappings | Thread through a labyrinth |
| Argus | Observation quality and diagnostics | Watchfulness |
| Mnemosyne | Filter history | Memory |
| Penelope | Backward smoothing | Weaving and unweaving |
| Oracle | Ephemeris provider | Source of predictions |
| Ithaca | Reference trajectory result | Destination |

ChronosClockMapper and ChronosClockTracker are the adopted Chronos component names, for the single-segment affine clock mapping primitive and the two-state bias-drift Kalman clock tracker respectively. Atlas is adopted as the namespace navref::atlas for geodetic and local-frame transformations. Oracle is adopted as navref::gnss::Oracle, the owning broadcast ephemeris selection index; the pure propagate_gps function remains independently callable. MnemosyneFilterHistory is the adopted filter-history buffer, and PenelopeRtsSmoother is the adopted backward RTS smoother. Other names remain proposals. Keep established algorithm names such as WLS, ESKF, RTS, LAMBDA and UD identifiable. Prefer descriptive directory names and namespaces at first, and use the glossary for component names. Public data names should not require knowing mythology.

## 3. C++17 conventions

| Entity | Proposed convention | Examples |
| --- | --- | --- |
| Namespace | lowercase snake_case | navref, navref::gnss |
| Type / class / enum | PascalCase | GnssTime, ChronosClockMapper |
| Function / method | snake_case | map_to_gpst, predict_pseudorange |
| Local variable / parameter / struct field | snake_case | position_ecef_m, tracking_arc |
| Private member | trailing underscore | clock_segments_ |
| Named constant | kPascalCase | kGpsEpoch, kSpeedOfLightMps |
| Enum value | PascalCase | Float, Fixed, Invalid |
| File / directory | snake_case | gnss_time.hpp, state_layout.cpp |
| Build target | descriptive lowercase snake_case | navref_core, navref_tests |

Use .hpp/.cpp for C++ headers and implementation. Prefer #pragma once consistently. Public headers are under include/navref; implementation details stay private when possible. Include what you use; do not use a global using namespace directive in a header.

Use established algorithm terminology for numerical operations. A filter or smoother class names the estimator (e.g. IonosphereFilter); a Kalman prediction is time_update and a correction using observations is measurement_update. Use initialize for initialization and process_epoch for an orchestration method combining state/arc lifecycle, time update and one or more measurement updates. Do not name a full epoch operation time_update, or call an individual correction filter. Preserve canonical terms such as innovation, residual, gain, covariance, marginalize, condition, and smooth. Expose separate numerical operations only where their ordering and state invariants can be enforced; no generic estimator base is required.

Use explicit frame and unit suffixes when a type does not already encode them. Short conventional mathematical names (F, H, P, Q, R, K, dt, etc.) are acceptable inside tightly scoped numerical derivations with a clear mapping to the mathematical reference. Use descriptive names at interfaces; avoid a bare x or R where the physical meaning is ambiguous. Distinguish measurement covariance from rotation matrices. Do not encode state indices in multiple modules.

Formatting is clang-format based on LLVM, four-space indentation, 100-column target, no tabs, committed as `.clang-format` with `FixNamespaceComments: false`. Prefer braces for control flow. Comment requirements are defined in Section 5.

## 4. C++ design

- Prefer value semantics, RAII, standard library containers and const-correctness. Use unique ownership by default; shared ownership only where actually needed. Raw pointers are non-owning when used; prefer references for required inputs.
- Classes that maintain mutable state coupled to an external resource (owned or borrowed) must explicitly define their copy and move semantics. Disable copy construction, copy assignment, move construction and move assignment with = delete unless the operation is needed and has well-defined semantics that preserve resource and state invariants. If moving is supported, specify the valid moved-from operations and resource lifetime requirements. Use compile-time type-trait assertions to guard intentional restrictions. Ordinary value types may retain appropriate compiler-generated special members.
- Use strong domain types at critical boundaries (time, satellite/signal identity, frame/units as appropriate); avoid creating a wrapper for every scalar prematurely. Do not encode invalid measurements as zero.
- Prefer small pure functions, explicit dependencies and composition. Avoid global mutable state, singleton registries, heavy template metaprogramming and virtual hierarchies without a demonstrated need.
- Use std::optional for legitimate absence; report invalid configuration, corrupt input and numerical failures with explicit context. Use exceptions for unrecoverable setup/I/O errors at controlled boundaries and explicit result/status for expected algorithm-level failure. C++17 has no std::expected; choose a small result type only if needed. Do not swallow failures. CLI maps failures to nonzero exit codes.
- Eigen: fixed-size blocks where dimensions are constant, dynamic sizes where necessary. Use stable factorizations and solves rather than explicit inverses. Avoid dangling expression references and aliasing; use evaluated temporaries when necessary. Do not enable fast-math or march=native by default.
- Keep vendor parsers, physical models, state lifecycle, numerical kernels and output adapters separate. No third-party dependency additions without a clear purpose, pinned version and license record.

## 5. Documentation and comment policy

### Function-level documentation

Every explicitly defined named C++ function must have a Doxygen block immediately before its definition, including public/private functions, constructors, destructors, operators, templates and inline definitions. Document test cases as well. For declarations separated from definitions, keep the authoritative function documentation at the definition; avoid duplicate blocks. Trivial anonymous callbacks need not have independent Doxygen blocks; document non-obvious callback contracts where necessary.

Use English documentation. Include @brief for purpose, @param for each parameter (meaning, units, frame and constraints where applicable), and @return for non-void return values. Constructors, destructors and void functions do not need a fictitious return description. Use @tparam, @details, @pre, @post, @throws, @note, @warning and @see when relevant. Identify output/reference parameters and side effects as appropriate. There is no prescribed length limit for function documentation.

### Implementation comments

Prefer self-explanatory identifiers, types and structure. Beyond required Doxygen documentation, avoid comments that repeat the code. Add concise ordinary comments only when similar names invite confusion or non-obvious internal constraints, numerical choices, frame conventions, protocol requirements or boundary conditions need explanation.

Do not put literary backstories, development diaries, experiment records, benchmark data or extended supporting discussions in core source. Record those in GitHub Issues, experiment artifacts or design documents as appropriate. Maintain full mathematical derivations in mathematical-reference.md and use @see to reference them. Keep all documentation current when the implementation changes.

### Comment syntax

Use block comments exclusively in NavRef-owned C++ code: ordinary comments use `/* ... */`, and Doxygen documentation uses `/** ... */`. Do not use line-comment syntax (`//`, `///`, or `//!`), including trailing namespace comments. This does not prohibit those characters in string literals or URLs. For languages and formats where C-style comments are invalid (e.g., Python, CMake, YAML), use native syntax. Do not rewrite third-party source or required license notices.

Configure clang-format with FixNamespaceComments: false to prevent automatic insertion of line comments.

## 6. Python and configuration

Follow PEP 8 naming for analysis scripts: snake_case functions/variables and PascalCase classes. Use pathlib, explicit integer timestamp handling, clear units and testable functions. Record analysis dependencies and versions; use a reproducible environment as tooling grows. Keep configuration keys and CSV/JSON field names descriptive snake_case with explicit units and schema versions.

## 7. Tests and theory synchronization

Use GoogleTest for C++ and an appropriate Python test framework when required. Organize tests by module; name cases by behavior, not implementation steps. Prefer synthetic fixtures with known mathematical expectations and small approved real-data snippets. Use tolerances justified by the scale and numerical precision, not a single arbitrary epsilon. Add regression tests for fixed bugs.

Each algorithm change that alters math, assumptions, units, signs or numerical approximations must update mathematical-reference.md in the same change. Link non-obvious code to the relevant section and maintain test traceability. Keep engineering design documents and the glossary aligned with implementation.

## 8. Phase 0 implementation sequence

1. Minimal CMake project, C++17, pinned dependencies, build presets, format configuration, basic CLI and GoogleTest smoke test.
2. CI for Ubuntu 24.04 and an available Apple Silicon macOS runner; confirm actual runner label and architecture at implementation time.
3. Common GPST time, satellite/signal identity and observation types with unit tests.
4. Minimal configuration validation and diagnostics, then Phase 1 parser and standalone GNSS work.

Phase 0 of this sequence is implemented: CMake presets, pinned dependencies, CI on Ubuntu 24.04 and macOS 15 arm64, common types, configuration preparation, and GoogleTest. Create later directories and dependency declarations only when a module needs them. Keep commits reviewable. Build and test both configurations before claiming cross-platform support.

## 9. Git and pull-request workflow

From Phase 1 onward, all changes to main (including code, documentation, tests, configuration and CI) must be introduced through a pull request. Never push directly to main or use an API to update the main ref. Start from the current main in a dedicated branch: feat/, fix/, refactor/, docs/, test/ or chore/ followed by a concise description.

Open a PR targeting main with the scope, implementation decisions, theoretical changes if applicable, tests, CI status, and known limitations. All required CI jobs must pass. Obtain explicit repository-owner approval before merging; CI success alone does not authorize an agent to merge. Prefer squash merge and delete the completed branch after merge. Do not bypass repository protection rules. Record experiments and development discussions in issues or experiment artifacts rather than source comments.

### Doxygen commands

Use multiline `/** ... */` documentation blocks for functions. Each Doxygen command (`@brief`, `@param`, `@return`, `@throws`, `@note`, etc.) starts on its own ` * @...` line. Never combine commands on one line, even for short functions. Continuation prose may occupy following ` * ` lines. Example:

```cpp
/**
 * @brief Identify a UBX message.
 * @param frame Validated frame.
 * @return True if the class and ID match.
 */
```

The `doxygen_io_style` CTest checks migrated UBX/NMEA/audit sources and tests for multiple Doxygen commands on one line and literal `\\n` after documentation blocks. Other modules can be migrated separately.
