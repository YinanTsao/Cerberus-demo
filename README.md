# CERBERUS — Artifact Repository

This repository contains the input files and placement plan outputs
for the scheduling experiments presented in the paper, along with
the Python implementations of CERBERUS, the eviction baseline, and
the optimal solver used in the heuristic performance comparison.

> **Note:** This is an anonymous artifact submission for review purposes.
> The repository demonstrates the core scheduling components and
> reproduces the placement plans reported in the paper.
> Full documentation and a complete reproduction guide will be
> provided upon acceptance.

---


## Repository Structure

```
.
│
├── input/
│   ├── multi_site/                # Multi-sites input (Section V-E)
│   └── single_site/                # Single-site scenario with graceful degradation input (Section V-D)
│
├── models/
│   ├── Cerberus.py               # Cerberus model with MCS heuristic and degradation integrated
│   ├── Eviction.py                # Eviction strategy as baseline in Multi-site
│   └── Gopt.py                 # Model Gopt used in performance comparison (Section V-F)
│
└── output/
    ├── multi_site/                # Placement plans for multi-site experiments
    └── single_site/                # Placement plans for single-site experiments
```

---

## Scenarios

### Single-site with graceful degradation (`input/single_site/`)
Corresponds to Section V-D (RQ2). Input files encode the three-application
(Thumbnailing at high priority, OCR at medium, MatrixProduct at low priority)
single-site scenario used to evaluate CERBERUS's graceful degradation
mechanism under increasing request rates and resource scarcity.

### Multi-site, multi-application (`input/multi_site/`)
Corresponds to Sections V-E and V-F (RQ3/RQ4/RQ5). Input files encode the
five-site, four-application scenario (Thumbnailing, OCR, MatrixProduct,
Translator) used to evaluate CERBERUS's global placement decisions under
both `min_slots` and `min_cost` objectives, and the eviction baseline
comparison under configurations #5 and #7.

---

## Running the Schedulers

**Requirements:**
- Python 3.8+
- [Gurobi Optimizer](https://www.gurobi.com) (with a valid licence)
- `scipy`, `numpy`

**Generate a placement plan with CERBERUS:**
```bash
python models/Cerberus.py --round 1 --input input/<scenario>/<config>.json
```

**Generate a placement plan with the eviction baseline:**
```bash
python models/Eviction.py --round 1 --input input/multi_site/<config>.json
```

**Run the optimal solver Gopt:**
```bash
python models/Gopt.py --round 1 --input input/multi_site/<config>.json
```

The output JSON files contain the placement plans as reported
in the paper (number of instances per application per site,
user group assignments, and predicted P99 latencies).

---

## Input File Format

Each input JSON file specifies:
- Edge site capacities (in resource slots) and pricing
- Application definitions (resource demands, service rates,
  SLO and SLT thresholds, priority levels)
- User group definitions (request rates, network latencies
  to each site)
- Optimization objective (`min_slots` or `min_cost`)

---

## Output File Format

Each output JSON file contains the placement plan produced
by the scheduler:
- Number of instances allocated per application per site
- Assigned Local User Groups per application per site
- Request rate from each assigned Local User Group

---

## Relation to Paper

| Experiment | Input folder | Paper section |
|---|---|---|
| Single-site, with graceful degradation | `input/single_site/` | Section V-D |
| Multi-site, multi-application | `input/multi_site/` | Section V-E and V-F |