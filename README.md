# Aqueous Solubility Prediction from Molecular Structure

I built a model that predicts how well a small organic molecule dissolves in water (logS, log mol/L), using RDKit descriptors and Morgan fingerprints. My main goal was not to get the best possible number. It was to evaluate the model honestly and to find out where it fails.

## Key results

Murcko scaffold split, 8,791 curated compounds:

| Model | RMSE | MAE | R² |
|---|---|---|---|
| Mean baseline | 2.32 | 1.80 | -0.16 |
| Linear regression, 9 descriptors | 1.81 | 1.22 | 0.29 |
| Linear regression + ratio features | 1.75 | 1.20 | 0.34 |
| Morgan fingerprints only (random forest) | 1.88 | 1.41 | 0.23 |
| Random forest, 9 descriptors | 1.33 | 0.97 | 0.62 |
| Gradient boosting, descriptors + fingerprints | **1.23** | **0.90** | **0.67** |

![Predicted vs experimental, scaffold split](figures/predicted_vs_experimental_scaffold.png)

A MAE of 0.90 means the typical prediction is off by about one log unit. In practice that is a factor of 10 in real solubility. If the model says a compound dissolves at 1 mg/mL, the true value can be anywhere between 0.1 and 10 mg/mL. That is not good enough to plan a formulation. It is good enough to rank thousands of compounds and decide which ones to make first.

On the official TDC benchmark the same model gets **MAE 0.837 ± 0.007**.
That would be 11th out of 19 on the public leaderboard.

## Why solubility matters

A compound that does not dissolve cannot be absorbed. Poor water solubility is one of the common reasons a drug candidate fails. Measuring it needs real material, which often does not exist yet at the early discovery stage. So a prediction from structure alone is useful: it lets you rank compounds before you synthesise them.

## Data

I used AqSolDB, which holds 9,982 water solubility measurements collected from nine public sources (Sorkun, Khetan & Er, *Scientific Data* 2019). I accessed it through Therapeutics Data Commons.

logS covers more than 15 log units, from -13.2 to +2.1. The standard deviation of the target is 2.37 before curation and 2.31 after. This is the number a model has to beat. If you predict the mean for every
compound, your RMSE is about that value.

The distribution has a long left tail and a small bump near logS -7. Those are pigments and environmental chemicals, which come from the materials-science datasets that were merged into AqSolDB.
![Distribution of logS](figures/solubility_distribution.png)

There are no duplicate SMILES in the TDC version, so I did not have to decide how to merge repeated measurements. When I canonicalised every SMILES with RDKit, the output matched the strings already in the file. That confirms the standardisation the authors describe in their paper.

One thing to keep in mind about this field: a 2024 review in *Scientific Data* tested published solubility models on a newly curated set and reported poor results. It also showed how much the numbers depend on
interlaboratory variation and on the ionic state of the compound. So part of the error any model shows here comes from the measurements themselves, not from the model.

## Curation

| Filter | Removed | Why |
|---|---|---|
| Invalid SMILES | 2 | N-oxides written with an impossible nitrogen valence. RDKit rejects them |
| Carbon-free entries | 325 | Metals, metal oxides, ceramics and inorganic salts. Descriptors like logP mean nothing for these |
| Multi-component entries | 1,098 | Salts and mixtures. The measured value belongs to the salt, but descriptors from the parent molecule describe something else |

This left 8,791 single-component organic compounds. The filters overlap, so 1,191 rows were removed in total, not 1,425.

I could have kept the salts and used only the largest fragment. That keeps more data, but it labels the parent molecule with the solubility of the salt, and those can differ by orders of magnitude. I chose the smaller, cleaner set so the applicability domain stays clear. The other option is listed under future work.

## Descriptors

I used nine descriptors. I picked each one because it has a known physical link to solubility: lipophilicity (logP), size (MolWt, HeavyAtomCount), polarity and hydrogen bonding (TPSA, HBD, HBA), and three proxies for how well a molecule packs in a crystal (aromatic rings, rotatable bonds, FractionCSP3).

logP has the strongest correlation with logS (-0.77) and carries 73% of the feature importance in the random forest.
![logP vs logS](figures/logp_vs_logs.png)

TPSA surprised me. Its correlation is only +0.09, although polar surface should help solubility. The reason is that TPSA also grows with molecular size, and size pushes solubility down. The two effects cancel. When I divided by molecular weight, the correlation went up to +0.50. HBD/HeavyAtomCount behaved the same way: +0.21 became +0.44.

These two new features helped linear regression (R² 0.29 to 0.34) but barely changed the random forest (0.62 to 0.63). A tree can already build the ratio by splitting on both columns, so I was not giving it new
information. Feature engineering helps more when the model is more restricted.

Morgan fingerprints alone did badly (R² 0.23). Solubility depends on the whole molecule, while a fingerprint records which fragments are present. Under a scaffold split most of those fragment bits never appear in training, so the model cannot use them. Fingerprints combined with descriptors gave the best result.

## Evaluation

I compared two ways of splitting the data.

**Random split.** A random forest on nine descriptors gets RMSE 0.95 and R² 0.83.

**Murcko scaffold split.** Whole ring systems go to either training or test. There are 1,701 scaffolds, about five molecules each, so the set is chemically varied. The same model drops to RMSE 1.33 and R² 0.62.

That is 40% more error, and it is the main result of this project. A random split leaves close analogues of the test compounds in training, so the model partly recognises instead of predicting. I report the scaffold numbers as the real ones, because a model in use meets new series, not copies of what it already saw.

Linear regression fell much harder than the tree models across the two splits (R² 0.69 to 0.29). It seems the linear shape of the descriptor-solubility relationship does not carry over to new chemotypes.

### A problem with the scaffold split

A Murcko scaffold is empty for a molecule with no rings. All 2,260 acyclic compounds, 26% of the set, end up in one group, and that group goes entirely into training. So the test set contains only ring compounds.

Acyclic compounds are also more soluble than average: their mean logS is -1.9 against -3.0 overall. Because of that, the split moves the target distribution too. Training mean is -2.84, test mean is -3.70. This is why a baseline that predicts the training mean gets R² -0.16 instead of 0.

So part of the drop from random to scaffold is a shift in the data, not only a harder prediction task. This happens with the standard Murcko approach, but I have rarely seen it reported.

## Error analysis

MAE is 0.90 log units, the median is 0.68, and the largest single error is 8.23. The errors are skewed: a small number of bad predictions pull the mean up. I report both mean and median for that reason.

The errors are not random:

| Experimental logS | n | MAE | Mean signed error |
|---|---|---|---|
| -14 to -8 | 59 | 1.51 | +1.50 |
| -8 to -6 | 200 | 1.15 | +0.77 |
| -6 to -4 | 462 | 0.97 | +0.41 |
| -4 to -2 | 655 | 0.77 | +0.05 |
| -2 to 0 | 321 | 0.80 | -0.52 |
| 0 to 3 | 62 | 0.94 | -0.88 |

The signed error falls steadily from +1.50 to -0.88 and crosses zero near logS -3, which is the training mean. The model pulls everything towards the middle. For the least soluble compounds it is too optimistic by 1.5 log units on average.

Only 59 test compounds (3%) sit below logS -8. That is where the model is weakest, and it is also where a discovery project most wants an answer.

### The ten worst predictions

They fall into three groups.

**Dyes and pigments.** Reactive, triarylmethane, anthraquinone and methine dyes. The errors go both ways. Flat pigments with high crystal lattice energy are predicted far too soluble. Sulfonated and cationic dyes are predicted far too insoluble: Procion Blue MX-R has an experimental logS of +0.20 and the model said -5.83. The model has no way to see either the lattice energy or the ionic character.

**Ionisable compounds.** A dithiophosphoric acid came out five log units too insoluble. None of my descriptors carries pKa or charge, and an acid can differ by orders of magnitude between its neutral and its ionised form.

**Organometallic and ceramic entries.** An antimony bicycle and boron carbide. Both contain carbon, so my carbon filter let them through. This is a hole in my curation and I found it only during error analysis.

### Applicability domain

| Max Tanimoto similarity to training set | n | MAE |
|---|---|---|
| 0.0 – 0.3 | 354 | 1.00 |
| 0.3 – 0.4 | 510 | 0.96 |
| 0.4 – 0.5 | 402 | 0.87 |
| 0.5 – 0.7 | 385 | 0.82 |
| 0.7 – 1.0 | 108 | 0.73 |

Error falls as similarity rises, so similarity can be used as a confidence score. But the change is only 37% across the whole range, so it is a soft signal. Chemical class matters more. A dye that sits close to the training set is still predicted badly.

## TDC benchmark comparison

Everything above uses my own curation and my own split, so it cannot be compared with published numbers. To get a comparable figure I ran the same model through the official TDC ADMET protocol: the full uncurated dataset, the fixed benchmark split and five seeds. The result is **MAE 0.837 ± 0.007**.

| Rank | Model | MAE |
|---|---|---|
| 1 | MiniMol | 0.741 ± 0.013 |
| 8 | RDKit2D + MLP | 0.827 ± 0.047 |
| 9 | Basic ML | 0.828 ± 0.002 |
| 10 | Chemprop | 0.829 ± 0.022 |
| — | **This work** | **0.837 ± 0.007** |
| 11 | GCN | 0.907 ± 0.020 |
| 15 | AttrMasking | 1.026 ± 0.020 |

Three things stand out.

The distance to ranks 8 to 10 is smaller than their own standard deviations, so the middle of this leaderboard is not really separated. My model, Chemprop and RDKit2D + MLP are in the same group.

My seed-to-seed standard deviation, 0.007, is one of the lowest on the board. Chemprop reports 0.022 and CMPNN 0.038. A stable model matters if anyone is going to use it.

I did no hyperparameter tuning at all. The model runs on library defaults.

So nine simple descriptors plus fingerprints plus an untuned gradient boosting model can match graph neural networks on this dataset. MiniMol, the model in first place, was pretrained on about six million molecules. The remaining gap looks like a difference in pretraining scale rather than in architecture.

I checked these leaderboard values in December 2026. They should also be read next to the published audits of reproducibility and data leakage in top-ranked TDC models.

## Limitations

**No melting point.** The general solubility equation uses melting point together with logP, because a molecule has to leave the crystal before it dissolves. I do not have it, which puts a ceiling on how accurate this model can be, and explains why flat high-lattice-energy compounds go wrong.

**No ionisation state.** No descriptor here carries pKa or charge, so acids, bases and permanently charged molecules are handled badly.

**Heavy dependence on logP.** logP carries 73% of the feature importance, and Crippen logP is itself a calculated value, not a measurement. So I am predicting one estimate from another, and I inherit the weaknesses of the method behind it.

**Split artefact.** All acyclic compounds are in training, so my scaffold numbers describe ring compounds only.

**Curation gap.** Organometallic and ceramic entries that contain carbon got past my filter.

**Extremes.** Tree models average over training values, so they cannot predict outside the range they have seen.

## Future work

- Tune the gradient boosting hyperparameters
- Add pKa or charge-state descriptors
- Keep the salts using the largest fragment, and compare the two versions
- Add an explicit metal and element filter
- Spread acyclic compounds across both sides of the scaffold split, to
  separate the distribution shift from the real difficulty
- Weight or resample the sparse low-solubility region

## Repository

```
data/processed/   curated dataset
figures/          plots used in this README
notebooks/        the full analysis
```

## How to run it

```
git clone https://github.com/BetulKaradoganHezam/aqueous-solubility-prediction
cd aqueous-solubility-prediction
py -3.11 -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt --no-deps
```

Then open `notebooks/01_data_exploration.ipynb` and run it. The dataset downloads by itself through Therapeutics Data Commons.

You need Python 3.11. PyTDC pins `scikit-learn==1.2.2` and `numpy<2.0.0`, and neither builds on Python 3.13. The `--no-deps` flag is there for the same reason: every package is already pinned in `requirements.txt`, so pip does not need to resolve anything.

## Note on AI assistance

I used AI assistance while writing the code and organising this project. The curation decisions, the chemical interpretation and the choice of what to investigate are mine. I ran every step myself and checked the results.

## References

- Sorkun, M.C., Khetan, A., Er, S. AqSolDB, a curated reference set of
  aqueous solubility and 2D descriptors for a diverse set of compounds.
  *Scientific Data* 6, 143 (2019).
- Llompart, P. et al. Will we ever be able to accurately predict solubility?
  *Scientific Data* 11, 303 (2024).
- Huang, K. et al. Therapeutics Data Commons: Machine Learning Datasets
  and Tasks for Drug Discovery and Development. *NeurIPS Datasets and
  Benchmarks* (2021).
- RDKit: Open-source cheminformatics. https://www.rdkit.org

## License

MIT