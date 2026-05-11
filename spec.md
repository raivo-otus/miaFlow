# miaFlow Package Specification

> Working name: miaFlow (also proposed: miaPlan, miaPipe). This document uses **miaFlow** throughout.

---

## 1. YAML Plan Layer

### 1.1 Purpose and Design Philosophy

The YAML plan file is the **sole user-facing interface** to the pipeline. It separates *what to do* (configuration) from *how to do it* (the R execution engine). Users should be able to:

- Define a full analysis by editing a single plain-text file
- Reproduce any prior analysis by re-running the same YAML against the same data
- Version-control their analysis configuration alongside their data and results
- Share and adapt pipelines without touching R code

The YAML is intentionally **declarative**: it describes the desired analysis, not execution steps. The engine is responsible for translating it into a runnable pipeline.

### 1.2 File Structure

A miaFlow plan file has three top-level sections:

```yaml
pipeline:    # Metadata about this analysis run
data:        # Input data sources
steps:       # Ordered list of analysis steps
```

#### `pipeline` — Metadata

```yaml
pipeline:
  name: gut_microbiome_study        # Human-readable label; used in report titles
  version: "1.0"                    # Plan version for reproducibility tracking
  description: >                    # Optional free-text description
    16S rRNA analysis of gut samples from cohort A.
```

All fields except `name` are optional. `name` is required and must be a string with no spaces or special characters beyond `_` and `-`.

#### `data` — Input

```yaml
data:
  format: biom              # biom | tsv | rds | phyloseq
  path: data/otu_table.biom
  metadata: data/metadata.tsv   # sample metadata (TSV with rownames = sample IDs)
  tree: data/tree.nwk           # optional phylogenetic tree
  taxonomy: data/taxonomy.tsv   # optional; ignored if embedded in biom
```

`format` and `path` are required. All other fields are optional.

Supported formats and their expected inputs:

| Format | Path points to | Metadata required separately |
|---|---|---|
| `biom` | `.biom` file | Optional (may be embedded) |
| `tsv` | OTU/ASV count table | Yes |
| `rds` | Saved `TreeSummarizedExperiment` | No |
| `phyloseq` | Saved `phyloseq` object (`.rds`) | No |

#### `steps` — Analysis Steps

`steps` is an ordered list. Each step has the following fields:

```yaml
steps:
  - id: <string>          # Required. Unique identifier for this step.
    type: <string>        # Required. Maps to a module (see §2.3).
    params:               # Optional. Module-specific parameters.
      <key>: <value>
```

- `id` must be unique within the file. It is used as the `{targets}` target name and in output file names.
- `type` must match a registered module name exactly.
- `params` is a key-value map. Keys and accepted values are defined per module (see §2.3). Unknown keys are an error. Missing required keys are an error.
- Steps are executed in list order unless the engine determines a different order is required from the data dependency graph.

### 1.3 A Complete Example

```yaml
pipeline:
  name: cohort_A_16S
  version: "1.0"

data:
  format: biom
  path: data/cohort_a.biom
  metadata: data/metadata.tsv
  tree: data/tree.nwk

steps:
  - id: filter_low_prevalence
    type: filter_features
    params:
      min_prevalence: 0.1
      min_abundance: 10

  - id: filter_samples
    type: filter_samples
    params:
      min_reads: 5000

  - id: agglomerate
    type: agglomerate_taxa
    params:
      rank: Genus

  - id: alpha
    type: alpha_diversity
    params:
      measures: [shannon, observed, chao1]

  - id: beta
    type: beta_diversity
    params:
      method: bray
      ordination: PCoA

  - id: differential
    type: differential_abundance
    params:
      formula: "~ condition + age"
      reference_level: control
```

### 1.4 Design Rationale

**Why YAML over R scripts?**
Existing mia workflows are written as R scripts or Rmarkdown documents. These are flexible but not easily portable, parameterizable, or auditable without reading R code. A YAML plan is readable by collaborators who are not R programmers, diff-able in version control, and machine-parseable for validation before execution begins.

**Why a flat step list, not a DAG declared in YAML?**
Explicit dependency declarations in YAML (e.g., `depends_on:`) add cognitive load without significant benefit for the common case, where steps form a linear chain on a single TSE object. The execution engine infers dependencies automatically (see §2.4). Explicit `depends_on` may be introduced in a future version for branching pipelines.

**Why one TSE object threading through all steps?**
The mia ecosystem centers on the `TreeSummarizedExperiment` as the primary data container. All analysis steps consume and return (or annotate) a TSE. This makes the data model consistent and predictable and allows the engine to construct the dependency chain automatically.

---

## 2. Execution Engine

### 2.1 Purpose

The execution engine is the internal R machinery that:

1. Reads and validates the YAML plan
2. Resolves each step to a registered module
3. Validates step parameters against module schemas
4. Auto-generates a `{targets}` pipeline in a hidden working directory
5. Executes the pipeline via `targets::tar_make()`
6. Keeps all pipeline internals invisible to the user

The user interacts with the engine through a single public function:

```r
miaflow::run("plan.yaml")
```

No other interaction with the pipeline internals is required or expected.

### 2.2 User Interface

```r
# Run (or resume) the pipeline defined in plan.yaml
miaflow::run(plan = "plan.yaml")

# Check pipeline status without running
miaflow::status(plan = "plan.yaml")

# Invalidate and re-run a specific step (by step id)
miaflow::invalidate(plan = "plan.yaml", step = "alpha")
```

These are the only public functions in the package that concern pipeline execution. Everything below this line is internal.

### 2.3 Module System

Each analysis type supported by miaFlow is implemented as a **module**. A module is an internal R object (not exported) that bundles:

1. A **schema** — declares which parameters the module exposes, which are required, their types, allowed values, and defaults.
2. A **run function** — takes a `TreeSummarizedExperiment` and a validated params list; returns an updated/annotated `TreeSummarizedExperiment`.

#### 2.3.1 Module Schema Definition

A module schema is an R list with the following structure:

```r
list(
  type        = "alpha_diversity",          # matches YAML `type:` field
  description = "Compute alpha diversity indices",
  params = list(
    measures = list(
      required    = TRUE,
      type        = "character",
      multiple    = TRUE,
      choices     = c("shannon", "observed", "chao1", "simpson", "faith_pd"),
      description = "Diversity indices to compute"
    ),
    assay_name = list(
      required    = FALSE,
      type        = "character",
      default     = "counts",
      description = "Which assay in the TSE to use as input"
    ),
    name = list(
      required    = FALSE,
      type        = "character",
      default     = "alpha",
      description = "Column name prefix for results stored in colData"
    )
  )
)
```

Schema field reference for each parameter entry:

| Field | Required | Description |
|---|---|---|
| `required` | Yes | Whether the user must supply this param in the YAML |
| `type` | Yes | R type: `"character"`, `"numeric"`, `"integer"`, `"logical"` |
| `multiple` | No | If `TRUE`, accepts a vector of values (default `FALSE`) |
| `choices` | No | If set, value must be one of these strings |
| `default` | No | Used when `required = FALSE` and user omits the param |
| `description` | Yes | Human-readable description for documentation and error messages |

A parameter must have either `required = TRUE` or a `default` value. Having neither is a module authoring error caught at package load time.

#### 2.3.2 Module Run Function Contract

```r
run_alpha_diversity <- function(tse, params) {
  # params is a fully validated and defaulted list
  # must return a TreeSummarizedExperiment
  tse <- mia::estimateDiversity(tse, measures = params$measures, ...)
  tse
}
```

The run function:
- Receives `tse`: a `TreeSummarizedExperiment`
- Receives `params`: a named list, already validated and with defaults applied
- Must return a `TreeSummarizedExperiment`
- Must not have side effects outside the TSE (no writing files, no global state)
- Should not catch errors internally — let them propagate for `{targets}` to handle

#### 2.3.3 Module Registration

Modules are registered at package load time into an internal environment:

```r
.miaflow_modules <- new.env(parent = emptyenv())

register_module <- function(schema, run_fn) {
  .miaflow_modules[[schema$type]] <- list(schema = schema, run = run_fn)
}
```

### 2.4 Pipeline Generation

#### Step 1 — YAML Parsing and Validation

The engine reads the YAML file using `{yaml}` and performs structural validation:

- All required top-level sections (`pipeline`, `data`, `steps`) are present
- `pipeline$name` is present and valid
- `data$format` is a recognized format
- `data$path` (and any other required paths) exist on disk
- Each step has `id` and `type`
- All step `id` values are unique
- Each step `type` resolves to a registered module
- Each step's `params` pass the module's schema validation:
  - No unknown keys
  - All required params are present
  - Values match declared types and, where applicable, `choices`

Validation errors are reported together (not one-at-a-time) with the step `id` and YAML key path included in each message. The pipeline does not start if any validation error exists.

#### Step 2 — Parameter Defaulting

After validation, the engine merges user-supplied params with module schema defaults, producing a complete, fully resolved params list for each step.

#### Step 3 — DAG Construction

The engine builds a linear dependency chain from the `steps` list:

```
load_data → step[1] → step[2] → ... → step[n]
```

Each step target depends on the TSE returned by the previous step. The first step's input is the TSE produced by `load_data`. This makes the dependency graph implicit and automatic for the common linear-pipeline case.

#### Step 4 — `_targets.R` Generation

The engine writes a `_targets.R` script into the hidden working directory (`.miaflow/`). This file is auto-generated on every call to `miaflow::run()` and must never be edited by hand. Its content is fully determined by the YAML plan.

Generated structure:

```r
# AUTO-GENERATED by miaflow — do not edit
library(targets)
library(miaflow)

tar_option_set(packages = c("mia", "miaViz", "TreeSummarizedExperiment"))

list(
  tar_target(tse_raw, miaflow:::load_data(path, format, metadata, tree)),
  tar_target(tse_filter_low_prevalence, miaflow:::run_step(tse_raw, "filter_features", <params>)),
  tar_target(tse_filter_samples,        miaflow:::run_step(tse_filter_low_prevalence, "filter_samples", <params>)),
  ...
)
```

Target names are prefixed with `tse_` followed by the step `id`.

#### Step 5 — Execution

```r
targets::tar_make(store = ".miaflow/_targets")
```

The `{targets}` store is placed inside `.miaflow/` so it is not visible at the project root. The store path is always `.miaflow/_targets` regardless of where `miaflow::run()` is called from.

### 2.5 Hidden Working Directory

All engine internals are confined to `.miaflow/` in the project root:

```
.miaflow/
  _targets.R          # auto-generated pipeline script
  _targets/           # targets object store (cache)
```

Users should add `.miaflow/` to `.gitignore`. miaFlow will offer to do this automatically on first run if `.gitignore` exists and does not already include the entry.

The YAML plan file and data inputs live in the user's working directory as normal files. The engine never writes anything outside `.miaflow/` except via the Output Layer (§3).

### 2.6 Error Handling

| Error type | Behaviour |
|---|---|
| YAML syntax error | Caught before validation; report line number |
| Validation error | Report all errors together; abort before running |
| Module not found | Caught at validation; suggest closest match by edit distance |
| Runtime error in step | Propagated by `{targets}`; step is not cached so it re-runs after fix |
| Partial pipeline failure | Completed steps remain cached; re-running resumes from last good step |

---

## 3. Output Layer *(Placeholder)*

> This section is a placeholder. The output layer will be expanded in a future revision to cover structured result exports and Quarto report generation.

### 3.1 Current Scope

The only output produced by the pipeline in the current implementation is the **final `TreeSummarizedExperiment` object** after all steps have been applied.

After a successful `miaflow::run()`, the user can retrieve it:

```r
tse <- miaflow::get_result("plan.yaml")
```

This reads the final TSE target from the `.miaflow/_targets` store and returns it to the R session. No files are written to the user's working directory unless explicitly requested.

### 3.2 Future Scope (Not Yet Specified)

- Per-step result export (`.rds`, `.tsv`) to a configurable `output/` directory
- Quarto report generation summarising diversity results, ordination plots, and differential abundance tables
- Export of intermediate TSE snapshots at user-specified steps
