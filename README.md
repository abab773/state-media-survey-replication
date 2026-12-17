# Economic and political messages from China

I reanalysed the 19-country survey experiment by Mattingly et al. (2025). I was interested in the respondents who were assigned one video from each country. Did the topic of the Chinese video matter when everyone had also received a US message?

**Main result.** Among the 1,456 people who answered the economic question in this group, those assigned a Chinese economic clip scored 0.571 points higher than those assigned a Chinese political clip (95% CI 0.408 to 0.734). Higher scores on the six-point scale favour China’s economic model. I gave the two US topics equal weight.

The estimate ranged from 0.320 to 0.834 when I omitted one clip at a time. Both extremes came from omitting a Chinese political clip. With only two Chinese clips per topic, the experiment cannot separate the topic from the production or the speaker.

## Run the analysis

1. Obtain the [authors’ replication package](https://doi.org/10.7910/DVN/CQ4FZR) under its terms. Locate `Data/clean.RData` and keep it outside this repository. No raw survey export, author script or credential is needed.
2. If needed, run `install.packages("estimatr")` in R. The checked environment used R 4.6.2 and estimatr 2.1.0.
3. From this directory, pass the path to the authors’ file as the only argument. Replace the example path with your local path.

```sh
Rscript --vanilla reproduce.R "/path/to/Data/clean.RData"
```

The script verifies the sample counts, runs the checks and creates local tables in `results/`. It records the R environment in `results/session.txt`. A repeat run replaces these generated outputs. No source data are written. If you use a custom R package library, make sure it is on the library path in the shell where you run the command.

## Reading the results

| File in results | Question and check |
|---|---|
| table1.csv | How did the four arms differ? The economic question has 5,946 responses among 6,276 assigned. The last row compares the magnitudes of the two movements relative to nature videos. |
| country_range.csv | Does that comparison depend on one country? |
| table2.csv | Which videos were assigned together? P = political, E = economic. China is the first letter. The mixed arm has 1,531 assignments and 1,456 economic responses. |
| factorial.csv | How large is the difference with each US topic? The four comparisons within each specification use Holm correction. |
| omit_clip.csv | How much does the average depend on one of the eight clips? |
| randomization.csv | How unusual is the average under the sharp null of no change in response or score? The simulation preserves counts within country and exact US clip, with seed 999 and 100,000 draws. |
| figure1.csv | Do the gaps differ across questions for the same 1,452 people? The two paired contrasts use Holm correction. Bounds use all 1,531 assignments and keep observed answers fixed. |

The contrasts within the mixed group are exploratory. On the same 1,452 respondents, the gap was 0.573 points for economic preferences, 0.296 for political preferences and 0.208 for world leadership. I compared the gaps using within-person score differences and checked the standard errors with a joint HC2 covariance matrix. The ordering across questions can change under extreme assumptions about missing answers.

## Scope and credit

This compact R version reproduces the numerical results of the main text from the authors’ cleaned data. It omits the original data cleaning, the comparison of imputation versions, figure styling and the separate CGTN text appendices. The input data and original experimental design belong to the cited researchers. AI tools assisted with code development, checks and writing.

- Mattingly, D., Incerti, T., Ju, C., Moreshead, C., Tanaka, S., & Yamagishi, H. (2025). [Chinese State Media Persuades a Global Audience That the “China Model” Is Superior: Evidence From a 19-Country Experiment](https://doi.org/10.1111/ajps.12887). *American Journal of Political Science, 69*(3), 1029–1046.
- Mattingly et al. (2024). [Replication data](https://doi.org/10.7910/DVN/CQ4FZR). Harvard Dataverse.
