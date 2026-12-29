# Analytical Multi-Objective Screening of Lead-Free HDPE/B4C/Bi2O3 and WO3 Nanocomposites

Open analytical dataset and verification workbook accompanying the manuscript:

> **Analytical Multi-Objective Screening of Lead-Free HDPE/B4C/Bi2O3 and WO3 Nanocomposites for Combined Neutron and Gamma Radiation Shielding**  
> Sumit Hasotkar — Independent Researcher, Vadodara, Gujarat, India  
> ORCID: https://orcid.org/0009-0009-0249-0668

## Repository Contents
* `Shielding_Screening_Workbook.xlsx` — Complete 42-formulation (21 Bi2O3 + 21 WO3, ≤30 vol% filler cap) gamma attenuation, thermal/fast neutron transport, ANSI/ANS-6.4.3 G-P broad-beam buildup, and sequential Halpin–Tsai / Hashin–Shtrikman micromechanical calculations, plus experimental literature validation (MAPE = 0.93%, R² = 0.989).
* `shielding_analysis.py` — Core analytical calculation and plotting script *(remove line if not uploaded)*.
* `shielding_journal_upgrade.py` — Publication-grade figure export script *(remove line if not uploaded)*.

## Reference Standards & Data Sources
* Photon cross-sections: NIST XCOM (Version 1.5, NIST Standard Reference Database 8)
* Broad-beam buildup factors: ANSI/ANS-6.4.3-1991 Geometric-Progression (G-P) formulation
* Neutron cross-sections: Sears (1992) thermal data and Kaplan (1989) fast-neutron removal cross-sections

## Citation
*(Update with your minted Zenodo DOI after publishing Release v1.0.0)*
```[span_1](start_span)[span_1](end_span)

---

## Step 3: Enable the Repository in Zenodo

1. Go to [zenodo.org](https://zenodo.org) and click **Log in** → **Log in with GitHub**.
2. Click your account/profile menu (top-right) → **GitHub**.
3. If your new repository is not listed yet, click **Sync now** (top-right) and wait a few seconds.
4. Locate `hdpe-b4c-bi2o3-wo3-shielding-screening` in the **Repositories** list and flip its toggle switch from **OFF** to **ON**.

*(Note: Flipping the switch tells Zenodo to listen for future releases; it does not create a DOI yet.)*

---

## Step 4: Publish a GitHub Release to Mint the DOI

1. Return to your repository page on GitHub.
2. In the right-hand sidebar, click **Releases** → **Create a new release** (or **Draft a new release**).
3. Configure the release:
   * **Choose a tag:** Type `v1.0.0` and click **Create new tag: v1.0.0 on publish**.
   * **Target:** `main`
   * **Release title:** `v1.0.0 — Verified Screening Dataset for Journal Submission`
   * **Describe this release:** `Initial archived release containing the verified 42-formulation HDPE/B4C/Bi2O3 and WO3 dual-radiation shielding screening workbook (<=30 vol% filler limit) and literature validation tables.`
4. Click **Publish release**.
5. Wait roughly 1–2 minutes, then refresh your **Zenodo → GitHub** page. Your repository will move under **Enabled Repositories** with a live green/blue **DOI badge** (e.g., `10.5281/zenodo.XXXXXXX`).

---

## Step 5: Polish Zenodo Metadata & Update Manuscript Section 6

1. On Zenodo, click the newly minted deposit for `v1.0.0` → click **Edit** (top-right).
2. Clean up the auto-imported fields so the citation looks like a formal dataset record:
   * **Resource type:** Select **Dataset** (or **Software** if scripts are the main artifact).
   * **Title:** `Dataset for: Analytical Multi-Objective Screening of Lead-Free HDPE/B4C/Bi2O3 and WO3 Nanocomposites for Combined Neutron and Gamma Radiation Shielding`
   * **Creators:** Format as **`Hasotkar, Sumit`**, Affiliation: `Independent Researcher, Vadodara, Gujarat, India`, ORCID: `0009-0009-0249-0668`.
   * **Description:** Paste your short 1-paragraph overview of the 42 formulations and validation benchmarks.
   * **Keywords:** Add `Radiation shielding`, `Polymer nanocomposites`, `HDPE`, `Boron carbide`, `Bismuth trioxide`, `Tungsten trioxide`, `ANSI/ANS-6.4.3`.
   * **License:** Confirm `CC-BY-4.0` (or `MIT`).
3. Click **Publish** to save the updated metadata (editing metadata does not change your DOI).
4. Copy the **Zenodo DOI URL** (`[https://doi.org/10.5281/zenodo.XXXXXXX](https://doi.org/10.5281/zenodo.XXXXXXX)`)—using the **Concept DOI** ("Cite all versions") from the right-hand Zenodo sidebar is usually best, because if a journal reviewer later asks you to update your Excel workbook (`v1.1.0`), that single link in your paper will automatically resolve to the newest version.
5. **Complete Section 6 in `Research Paper Write_Up_2.docx`:**

> **6. Data Availability Statement**  
> All analytical datasets and the Excel verification workbook (`Shielding_Screening_Workbook.xlsx`) [and Python reproduction scripts (`shielding_analysis.py` and `shielding_journal_upgrade.py`)] generated in this study are openly archived on GitHub (`[https://github.com/](https://github.com/)<your-username>/hdpe-b4c-bi2o3-wo3-shielding-screening`) and permanently indexed via Zenodo at [https://doi.org/10.5281/zenodo.XXXXXXX](https://doi.org/10.5281/zenodo.XXXXXXX).[span_2](start_span)[span_2](end_span)

6. *(Optional polish)* On Zenodo, click the **DOI badge** next to your deposit, copy the **Markdown** snippet, and paste it at the top of your GitHub `README.md` so visitors immediately see the archived DOI.

*(Tip: If you still plan to verify Row 2 of Table 2 [`70/10/20 Bi₂O₃`] in Phy-X/PSD before submitting to a journal, update the workbook first before creating `v1.0.0`, or publish `v1.0.1` later under the same Concept DOI.)*
