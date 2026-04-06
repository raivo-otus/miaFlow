Name is yet to be final, lets refer it as miaPlan for remaining documentation.
Tool name recommendations:
Datta: miaPlan
Rasmus: miaPipe
Nitin: can add it here

## Plan in short

miaPlan is a **YAML-driven workflow framework for microbiome data analysis** built on top of the **mia ecosystem** (TreeSummarizedExperiment-based workflows in R). 
The goal is to:

* Make microbiome workflows **reproducible, modular, and scalable**
* Separate **configuration (YAML)** from **execution (R engine)**
* Support **incremental computation** using `{targets}` or similar DAG-based execution
* Enable **parallel execution and HPC compatibility**
* Automatically generate **structured outputs and Quarto reports**
---

## Architecture Overview

miaPlan consists of:

1. **YAML Plan Layer**

   * Defines steps like:

     * data input
     * analysis/functions (diversity, association, etc.)
     * Parameters
     * outputs (tables, plots, reports)

2. **Execution Engine (R)**

   * Parses YAML into structured R objects
   * Maps steps → functions (mia, miaViz, Maaslin3, etc.)
   * Builds a **dependency graph (DAG)**
   * Executes using `{targets}`

3. **Output Layer**

   * Saves intermediate outputs (.rds, .tsv, plots)
   * Generates **Quarto reports**

4. **Future possible extensions**

   * Plugin system for custom steps
   * Knowledge graph integration

---

