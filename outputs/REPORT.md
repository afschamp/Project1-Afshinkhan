# Comprehensive Exploratory Data Analysis: PlasticList Pipeline

## 📊 Structural Overview
- **Total Processed Observations:** 618 records
- **Unique Monitored Products:** 236 items
- **Analyte Features Extracted:** 18 unique variables

## 🌍 Global Market Insights
Following the strict technical constraints of the data authors, this data represents a localized exploratory slice. 

- **Highest Environmental Footprint:** The most frequently quantified additive is **DEHP**, appearing in **100.0%** of all analytical evaluations.
- **Top Median Saturation Drivers:** The compounds presenting the most prominent baseline median values are **DIDA, DIDP, DEHT**.
- **Maximum Concentration Outliers:** The most volatile spikes across single servings were recorded for **BPS, DEHT, DEHP**.

## 🌲 Targeted Insight: Stanford University Observations
Evaluating campus food choices against the broader commercial baseline data yields the following metrics:

| Operational Sub-Segment | Sample Size | Mean Concentration (ng/serving) | Max Peak Observed (ng/serving) |
| :--- | :---: | :---: | :---: |
| **Stanford Campus Dining** | 4 | 544223.7 | 731666.4 |
| **Global Market Baseline** | 614 | 409874.3 | 76746950.0 |

### Stanford Isolated Sample Matrix
| product                                                             |   cumulative_load_ng |
|:--------------------------------------------------------------------|---------------------:|
| Stanford University Dining Meal (Beans, Chicken, Rice, Cauliflower) |               731666 |
| Stanford University Dining Meal (Beans, Chicken, Rice, Cauliflower) |               700098 |
| Stanford University Dining Meal (Beans, Chicken, Rice, Cauliflower) |               629045 |
| Stanford University Dining Hall Water                               |               116085 |

## 🔍 Interpretative Limitations & Caveats
1. **Serving-Size Dependent:** All quantitative metrics are mapped per standard industrial serving size, not per absolute gram. Large meals skew higher than dense micro-ingredients.
2. **Analytical Uncertainty:** Measurements close to zero include custom tracking markers (e.g., `<`), meaning precise boundaries represent safe statistical constraints rather than definitive proofs of toxicity.

## 📂 Data Inventory (Target Artifacts)
The pipeline successfully created **10 research assets** inside the `/outputs` folder:
- `analyte_summary.csv` (Chemical stats ledger)
- `product_totals.csv` (Aggregated load metrics)
- `correlation_matrix.csv` (Pearson r tables)
- `tag_counts.csv` (Categorical tag counts)
- `coverage.png` (Horizontal frequency chart)
- `boxplots.png` (Logarithmic spread analysis)
- `correlation_heatmap.png` (Additives interaction chart)
- `top_products.png` (Exposure risk rankings chart)
- `REPORT.md` (This analytical text layout)
