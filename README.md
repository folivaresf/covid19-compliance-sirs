# covid19-compliance-sirs

Code and data for the mathematical modelling in:

> **Bridging humans and numbers: incorporating social behaviour into a compartmental model of COVID-19 transmission**
> S. Ramazan Ali, J. Bélair, M. Caron-Diotte, A. Descours, É. Lacourse, F. Laliberté, F. Olivares Fernández, M. Pelletier-Dumas, L. Pujo-Menjouet, G. Ranson, R. de la Sablonnière.
> *Journal, year, DOI — to be added on publication.*

This repository contains the computations described in the **Supplementary Material**: calibration of a homogeneous SIRS model, calibration of a three-group SIRS model, and a counterfactual scenario.

It does **not** contain the longitudinal survey (*COVID-19 Canada: The end of the world as we know it?*) or the group-based trajectory and joint-trajectory analyses (SAS `PROC TRAJ`). Only the trajectory group assigned to each respondent is provided, in `Assigned_trajectories.csv`.

---

## Model in brief

COVID-19 transmission in Canada is modelled from **15 February to 31 December 2020** with a non-autonomous SIRS model. The transmission rate β(t) is piecewise constant over 12 intervals. The interval boundaries are:

- **Policy changes:** 16 Mar, 20 Mar, 25 Mar, 6 Apr, 19 May, 1 Jun, 15 Jun and 10 Jul 2020.
- **Other dates (seasons and school calendar):** 1 May, 24 Jul and 2 Sep 2020.

| Parameter | Meaning | Value in the code |
|---|---|---|
| γ | recovery rate | 1/7 day⁻¹ |
| χ (`xi`) | immunity-loss rate | 1/180 day⁻¹ in the group model; 1/30 day⁻¹ is the default in the homogeneous notebook |
| N | population | 37,000,000 (Canada) in the homogeneous model; 3,616 (survey sample) in the group model |

1. **Homogeneous model** (Supplementary §1), in `control_data_split_discont.ipynb`. One β is fitted on each interval independently. At the start of each interval, I is reset to the observed value and R is carried over from the previous interval. Each interval is fitted with `scipy.optimize.minimize` using **L-BFGS-B, TNC and SLSQP**, and the best result is kept. The search is bounded to ±0.1 around the initial guess. The output is the reference profile β_ref(t).

2. **Three-group model** (Supplementary §2), in `GROUPS_control_data.ipynb`. The groups are 1 = low compliance, 2 = intermediate compliance and 3 = high compliance. Each group has its own SIRS dynamics. Infections between groups use the term (βᵢ+βⱼ)/2 · SᵢIⱼ/N.
   - **Group sizes:** N₁, N₂ and N₃ are piecewise constant over four survey periods, with boundaries at weeks 6, 12 and 26.
   - **Migration between groups:** the net rates αᵢⱼ are computed from `Assigned_trajectories.csv` as (number of people moving i→j − number moving j→i) divided by the length of the period.
   - **Fitted parameters:** β₂ is fixed to β_ref. β₁ and β₃ are fitted together over the whole period with L-BFGS-B (stiff solver `BDF`). The objective is mean((I₁+I₂+I₃)/N − I_data)², and the bounds are β₁ ≥ β_ref ≥ β₃.

3. **Counterfactual scenario** (Supplementary §2.2), at the end of `GROUPS_control_data.ipynb`. Group 2 is merged into group 1 and takes group 1's transmission rate β₁. The scenario is simulated over the first 66 days (to 20 April 2020).

---

## Repository contents

| File / folder | Description |
|---|---|
| `control_data_split_discont.ipynb` | Homogeneous SIRS model. Fits β(t) interval by interval on the Worldometers data and prints the 12 estimated values of β (Supplementary Fig. 1). |
| `GROUPS_control_data.ipynb` | Three-group SIRS model: computes the αᵢⱼ, fits β₁ and β₃, plots the calibration figure (main text Fig. 5) and runs the scenario (Supplementary Fig. 2). |
| `chart-data2.csv` | Active COVID-19 cases in Canada from [Worldometers](https://www.worldometers.info/coronavirus/country/canada/), daily from 15 Feb 2020 to 12 Apr 2024. Only the first 321 rows (to 31 Dec 2020) are used. |
| `Assigned_trajectories.csv` | Compliance trajectory group (1 = low, 2 = intermediate, 3 = high) assigned to each survey respondent (3,616 rows). |
| `Save_hom/` | Saved output of the three-group fit: `beta.npy` (fitted parameters), `S1.npy` … `R3.npy` (compartment trajectories) and `ov_array.npy` (objective value at each iteration). |
| `Output_image.pdf` | Six-panel calibration figure (main text Fig. 5) written by `GROUPS_control_data.ipynb`. |
| `LICENSE` | MIT licence. |

### Data format

**`chart-data2.csv`**

```
x,day,y
0,Feb 15, 2020,7
```

Because the date contains a comma, each row has four fields while the header has three. pandas therefore uses the first field (day index 0, 1, …) as the row index, and the columns read as:

- `x`: month and day (`Feb 15`)
- `day`: year (`2020`)
- `y`: number of active cases

The notebooks join `x` and `day` into a `date` column, and divide `y` by 37,000,000 to get the infected fraction.

**`Assigned_trajectories.csv`**

There are two header rows:
- the first row holds readable labels: `Period 1` … `Period 4`, `Wave 1`, `Wave 2`
- the second row holds the SAS variable names: `id`, `twometers_traj1` … `twometers_traj6`

| Column | Content |
|---|---|
| first column | respondent ID |
| `Period 1` | wave 1, mandatory measures (spring 2020) |
| `Period 2` | wave 1, lifting of measures (early summer 2020) |
| `Period 3` | wave 2, mandatory measures (late summer 2020) |
| `Period 4` | wave 2, lifting of measures (fall–winter 2020) |
| `Wave 1`, `Wave 2` | trajectory group over each whole wave (not used by the model) |

Because of the second header row, pandas reads the values as strings, so the code compares them as text (`== "1"`).

The group sizes in each period, N₁ = [229, 296, 242, 179], N₂ = [1954, 2005, 2522, 2576] and N₃ = [1433, 1315, 852, 861], are typed directly into `GROUPS_control_data.ipynb`. They match the counts in this file.

---

## Requirements

- Python ≥ 3.9
- `numpy`
- `scipy`
- `pandas`
- `matplotlib`
- `jupyter`

Install them with:

```bash
pip install numpy scipy pandas matplotlib jupyter
```

## Usage

```bash
git clone https://github.com/<owner>/covid19-compliance-sirs.git
cd covid19-compliance-sirs
jupyter notebook
```

Run the notebooks from the repository root, since the data are loaded with relative paths.

1. **`control_data_split_discont.ipynb`** estimates β_ref(t) and prints it. These values are already copied into `GROUPS_control_data.ipynb` as the list `beta_t`. If you re-estimate them, update that list.

2. **`GROUPS_control_data.ipynb`** reloads the saved fit from `Save_hom/` by default and reproduces Fig. 5 and the scenario without redoing the optimisation.
   - **To redo the fit:** after the cell that defines the model, call `train_scipy_improved(ini)`. It is limited to 50 L-BFGS-B iterations and can take a long time. It overwrites the files in `Save_hom/` and `Output_image.pdf`.

---

## Data sources

- **Infection data:** Worldometers, *Canada COVID-19 statistics*, https://www.worldometers.info/coronavirus/country/canada/ (accessed *date*).
- **Behavioural data:** trajectory groups derived from the longitudinal survey *COVID-19 Canada: The end of the world as we know it?* (de la Sablonnière et al., 2020; Delvinia / AskingCanadians panel). The raw survey responses are not included. *Add a contact or the access conditions here if relevant.*

## Citation

If you use this code, please cite the article:

```bibtex
@article{ramazanali_covid_compliance_sirs,
  title   = {Bridging humans and numbers: incorporating social behaviour into a compartmental model of COVID-19 transmission},
  author  = {Ramazan Ali, Sahar and B{\'e}lair, Jacques and Caron-Diotte, Mathieu and Descours, Arnaud and Lacourse, {\'E}ric and Lalibert{\'e}, F{\'e}lix and Olivares Fern{\'a}ndez, Felipe and Pelletier-Dumas, Mathieu and Pujo-Menjouet, Laurent and Ranson, Gr{\'e}goire and de la Sablonni{\`e}re, Roxane},
  journal = {TBD},
  year    = {TBD},
  doi     = {TBD}
}
```

## References for the optimisation methods

- Byrd, R. H., Lu, P., Nocedal, J., & Zhu, C. (1995). A limited memory algorithm for bound constrained optimization. *SIAM J. Sci. Comput.*, 16(5), 1190–1208.
- Nash, S. G. (1984). Newton-type minimization via the Lanczos method. *SIAM J. Numer. Anal.*, 21(4), 770–788.

## Funding

Canadian Institutes of Health Research (CIHR, team grant 170633), Précrisa – FRQS, and NSERC (Discovery grant, J. Bélair). The authors thank BIRS (workshop 24w5286).

## Licence

Released under the MIT Licence. See [`LICENSE`](LICENSE).

## Contact

*Name, e-mail of the corresponding author or code maintainer.*
