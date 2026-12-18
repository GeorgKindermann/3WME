<div align="center">

  <p>
    <a href="assets/logo.svg"><img src="assets/logo.svg" alt="3WME Logo" height="80"/></a>
    &nbsp;&nbsp;&nbsp;
    <a href="assets/logoBuche.svg"><img src="assets/logoBuche.svg" alt="Beech" height="80"/></a>
    &nbsp;&nbsp;&nbsp;
    <a href="assets/logoFichte.svg"><img src="assets/logoFichte.svg" alt="Spruce" height="80"/></a>
    &nbsp;&nbsp;&nbsp;
    <a href="assets/foto.jpg"><img src="assets/foto.jpg" alt="Vienna Woods" height="80"/></a>
  </p>

  <h1>3WME</h1>
  <p>
    <strong>W</strong>iener <strong>W</strong>ald <strong>W</strong>achstums <strong>M</strong>odell<strong>E</strong> &ndash; <em>Viennese Forest Growth Models</em>
  </p>

</div>

---

**3WME** is a collection of forest growth models. Depending on the modeling approach and computational requirements, different model families are implemented in dedicated programming languages.

## 📂 Models & Languages

| Directory | Language | Model Type & Focus |
| :--- | :--- | :--- |
| **[`jl/`](jl/)** | **Julia** | **Yield Table & Stand-Level Models** (dominant height curves, mean height, total yield, DBH, normal forest simulation) |
| **[`r/`](r/)** | **R** | **Individual-Tree Models** (distance-independent competition and single-tree growth) |

## 🧭 Repository Structure

Each language directory separates the lean user-facing simulation package from parameter estimation:
* **Model Package** – Core simulation code and pre-fitted parameters
* **`calibration/`** – Parameter estimation scripts and workflows for adding custom tree species or yield tables
