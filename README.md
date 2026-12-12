# Longitudinal Causal Inference under Interference on Evolving Networks

This repository accompanies the manuscript and provides R implementations of localized longitudinal g-computation, inverse probability weighting (IPW), augmented IPW (AIPW), and centered network covariance estimation. It includes simulation examples and data preparation for the NetHealth application.

## Simulation examples

The code uses R and its standard packages (tested with R 4.6.0). From the repository root, run:

```sh
Rscript --vanilla simulation/example_simulation.R 1
Rscript --vanilla simulation/example_simulation.R 2
```

The examples correspond to two and three treatment occasions, respectively. Each run generates a single dataset and reports estimates of policy means and contrasts, standard errors, and marginal 95% Wald confidence intervals. An optional second argument specifies the random seed. Standard errors and interval endpoints are reported as `NA` when inference is invalid.

## NetHealth application

See [NetHealth data preparation](application/README.md) for the survey files and instructions.

## Citation and license

Please cite the accompanying manuscript when using the methods. See [CITATION.cff](CITATION.cff) for software citation information and [LICENSE](LICENSE) for the software license.
