# NetHealth data preparation

The primary analysis uses friendship networks from waves 2 and 4, self-reported beer use from waves 3 and 5, and self-rated health from wave 6. Both network representations share the same 53 focal participants, with the wave-2 network used at both treatment occasions in the frozen representation.

## Data

Download the Basic Survey and Network Survey CSV files from the [NetHealth project](https://sites.nd.edu/nethealth/data-2/). Follow the project's data-use instructions, including completing the notification form and notifying the project of any resulting publications or reports.

Place the following files in a local directory outside the repository. The script checks their versions.

- `BasicSurvey(3-6-20).csv`
- `NetWorkSurvey(2-28-20).csv`

## Preparing the data

From the repository root, run:

```sh
Rscript --vanilla application/prepare_nethealth.R "PATH_TO_SURVEY_DIRECTORY"
```

Replace the path with the directory containing the two survey files. The command prints sample and treatment-path counts. To access the prepared data in R, run:

```r
source("application/prepare_nethealth.R")
nh <- prepare_nethealth("PATH_TO_SURVEY_DIRECTORY")
```

The returned object contains focal data, participant histories, and local exposure records for both network representations. Keep participant-level data local.
