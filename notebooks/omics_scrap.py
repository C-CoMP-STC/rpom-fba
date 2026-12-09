import marimo

__generated_with = "0.23.0"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo

    return


@app.cell
def _():
    import pandas as pd
    import matplotlib.pyplot as plt
    from cobra.io import read_sbml_model

    return pd, plt, read_sbml_model


@app.cell
def _():
    import altair as alt

    return (alt,)


@app.cell
def _(pd, read_sbml_model):
    model = read_sbml_model("model/Rpom_05.xml")

    prot = pd.read_csv("data/clean/omics/prot.csv")
    prot
    return (prot,)


@app.cell
def _(prot):
    prot["ac_norm"] = prot["DSS3_ac_mean_abund"] / prot["DSS3_ac_mean_abund"].sum()
    prot["glc_norm"] = prot["DSS3_glc_mean_abund"] / prot["DSS3_glc_mean_abund"].sum()

    TCA = ["SPO0340",
    "SPO0343",  
    "SPO0344",  
    "SPO0346",  
    "SPO0347",  
    "SPO0349",  
    "SPO0358",  
    "SPO0359",  
    "SPO0360",  
    "SPO0361",  
    "SPO1498",  
    "SPO1905",  
    "SPO2157",  
    "SPO2222",  
    "SPO2312",  
    "SPOA0315"]

    ribosomal = [
    "SPO0148",  
    "SPO0229",  
    "SPO0484",  
    "SPO0485",  
    "SPO0486",  
    "SPO0487",  
    "SPO0488",  
    "SPO0493",  
    "SPO0494",  
    "SPO0495",  
    "SPO0496",  
    "SPO0497",  
    "SPO0498",  
    "SPO0499",  
    "SPO0500",  
    "SPO0501",  
    "SPO0502",  
    "SPO0503",  
    "SPO0505",  
    "SPO0509",  
    "SPO0510",  
    "SPO0512",  
    "SPO0538",  
    "SPO0802",  
    "SPO0812",  
    "SPO0974",  
    "SPO1691",  
    "SPO1692",  
    "SPO1976",  
    "SPO1989",  
    "SPO1990",  
    "SPO2281",  
    "SPO2282",  
    "SPO2283",  
    "SPO2492",  
    "SPO2965",  
    "SPO3181",  
    "SPO3253",  
    "SPO3256",  
    "SPO3257",  
    "SPO3284",  
    "SPO3500",  
    "SPO3501",  
    "SPO3509",  
    "SPO3510",  
    "SPO3513",  
    "SPO3514",  
    "SPO3598",  
    "SPO3599",  
    "SPO3823",  
    "SPO3824",  
    "SPO3825",  
    "SPO3826",  
    "SPO3840",  
    "SPO_Sp16SA",  
    "SPO_Sp16SB",  
    "SPO_Sp16SC",  
    "SPO_Sp23SA",  
    "SPO_Sp23SB",  
    "SPO_Sp23SC",  
    "SPO_Sp5SD",  
    "SPO_Sp5SE",  
    "SPO_Sp5SF"
    ]
    return TCA, ribosomal


@app.cell
def _(TCA, alt, prot):
    _chart = (
        alt.Chart(prot[prot["SPO_ID (ACCESSION)"].isin(TCA)])
        .mark_point()
        .encode(
            x="ac_norm",
            y="glc_norm",
            tooltip=[
                alt.Tooltip(field="SPO_ID (ACCESSION)"),
                alt.Tooltip(field="ac_norm", format=",.2g"),
                alt.Tooltip(field="glc_norm", format=",.2g"),
            ],
        )
    )

    _line = (
        alt.Chart(prot[prot["SPO_ID (ACCESSION)"].isin(TCA)])
        .mark_line()
        .encode(x="ac_norm", y="ac_norm")
    )

    (_chart + _line).properties(
        height=290, width="container", config={"axis": {"grid": True}}
    )
    return


@app.cell
def _(TCA, plt, prot, ribosomal):
    _tca = prot[prot["SPO_ID (ACCESSION)"].isin(TCA)]

    _df = prot[prot["SPO_ID (ACCESSION)"].isin(ribosomal)]

    _fig, _ax = plt.subplots()
    # _ax.scatter(_tca["glc_norm"], _tca["ac_norm"], alpha=0.7)
    _ax.scatter(_df["glc_norm"], _df["ac_norm"], alpha=0.7)
    _ax.plot(_df["ac_norm"], _df["ac_norm"], "0.8", zorder=-1)

    _ax.set_xlabel("Proteome Fraction (Glucose)")
    _ax.set_ylabel("Proteome Fraction (Acetate)")

    _ax.set_title("Ribosomal Protein Fractions")
    _fig
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
