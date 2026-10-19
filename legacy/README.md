# Historical source-only code

permitted_original_code contains reviewed project-local implementations, deduplicated
by original code SHA256. Every copy has an unconditional execution guard. Local
absolute-path string constants are replaced; scientific AST, numerical constants,
operators and formula branches are preserved. Formatting is normalized by ast.unparse.
See metadata/legacy_transformations.json for source and delivered hashes.

These files are source documents, not runnable adapters. Some legacy routines use
selected cohorts or previous manifests and must not be used as independent generators.
Their dependency closure and dataset versions require a separately reviewed adapter.

metadata/legacy_code_index.csv lists delivered reviewed sources only. Full excluded
source locator IDs and the25-file inventory remain internal outside this candidate. Source location
alone does not prove ownership. Third-party or unverified-origin source is not copied.
Protected package code and private dependencies are excluded, with counts and reasons
in the internal inventory. No protected member identifiers or hashes are published.
