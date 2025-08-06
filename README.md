# Cost-effectiveness analysis of a salt substitute intervention in Northern Peru

This repository analyzes the economic impact of a salt substitute intervention in northern Peru. The data belongs to the CRONICAS Center of Excellence in Chronic Diseases at the Universidad Peruana Cayetano Heredia (and the study participants) and is available upon reasonable request to its owners. The analysis in this branch represent a population-based Markov model. The model assumes scaling-up of the intervention for all the Tumbes population. 

## Packages used

- tidyverse
- haven
- heemod
- DiagrammeR
- skimr
- labelled
- data.table
- openxlsx
- lme4
- survival
- rigr

## To-do list

## Markov model

- [ ] Run the model with more flexible setting-up (e.g. rJAGS)
- [ ] Improve the model capturing other potential states (e.g. pre-HTA)
- [ ] Capture the independent effect of each CV event (e.g. stroke, MI, etc.)
- [ ] Capture the effect of the intervention across women and men
- [ ] Improve the code to consider age initial as discrete.
