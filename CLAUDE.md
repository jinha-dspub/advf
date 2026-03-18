# CLAUDE.md

This file provides guidance to Claude Code when working with this repository.

## Overview

`advf` is an R package for advanced statistical analysis in public health research, including mediation analysis, path analysis (SEM), and multinomial logistic regression. It is designed to complement the `tabf` package.

## Development Commands

```r
# Generate documentation
roxygen2::roxygenise()

# Build and check
R CMD build .
R CMD check advf_*.tar.gz

# Install locally
devtools::install()
```

## Architecture

### Core Functions (R/advf.R)

**Mediation Analysis:**
- `medf()` - Baron & Kenny mediation with Sobel test
- `medTabf()` - Mediation results HTML table

**Path Analysis (SEM):**
- `pathf()` - Path analysis using lavaan
- `pathTabf()` - Path analysis results table

**Multinomial Logistic:**
- `multinomf()` - Multinomial logistic regression
- `multinomTabf()` - RRR table
- `multinomPlotf()` - RRR forest plot

## Dependencies

- **lavaan**: For SEM/path analysis
- **nnet**: For multinomial logistic regression
- **mediation**: Optional, for bootstrap mediation

## Important Instructions

- NEVER create files unless absolutely necessary
- ALWAYS prefer editing existing files
- NEVER proactively create documentation files
