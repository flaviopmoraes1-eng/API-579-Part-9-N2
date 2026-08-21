import math

import altair as alt
import pandas as pd
import streamlit as st


LR_TABLE = [round(index / 100, 2) for index in range(100)] + [1.0] * 19
KR_TABLE = [
    1.000, 1.000, 1.000, 1.000, 1.000, 0.999, 0.999, 0.999, 0.998, 0.998,
    0.998, 0.997, 0.996, 0.996, 0.995, 0.994, 0.994, 0.993, 0.992, 0.991,
    0.990, 0.989, 0.988, 0.987, 0.986, 0.985, 0.983, 0.982, 0.981, 0.979,
    0.978, 0.976, 0.975, 0.973, 0.972, 0.970, 0.968, 0.966, 0.965, 0.963,
    0.961, 0.959, 0.956, 0.954, 0.952, 0.950, 0.947, 0.945, 0.942, 0.939,
    0.937, 0.934, 0.931, 0.928, 0.925, 0.921, 0.918, 0.914, 0.911, 0.907,
    0.903, 0.899, 0.894, 0.890, 0.885, 0.880, 0.875, 0.870, 0.865, 0.859,
    0.853, 0.847, 0.841, 0.835, 0.828, 0.821, 0.814, 0.806, 0.798, 0.790,
    0.782, 0.773, 0.764, 0.755, 0.745, 0.736, 0.726, 0.715, 0.705, 0.694,
    0.682, 0.671, 0.659, 0.647, 0.635, 0.623, 0.610, 0.598, 0.585, 0.572,
    0.559, 0.529, 0.499, 0.469, 0.439, 0.409, 0.379, 0.349, 0.319, 0.289,
    0.259, 0.229, 0.199, 0.169, 0.139, 0.109, 0.079, 0.049, 0.019,
]

SIGMA_REF_GEOMETRY = (
    "9C.3.4 Plate – Surface Crack, Semi-Elliptical Shape, Through-wall Membrane "
    "and Bending Stress (RPSCE1)"
)


def calcular_sigma_ysa(sigma_msys_mpa: float) -> float:
    """Relação confirmada: σysa = σmsys + 69 MPa."""
    return sigma_msys_mpa + 69.0


def calcular_t0(material: str, sulfur_level: str, sigma_msys_mpa: float):
    """Calcula T0 conforme a formulação do item 9F.4.3.2 da API 579."""
    material = str(material).upper().strip()
    if material not in {"A", "B", "C", "D"}:
        raise ValueError("Material inválido. Use A, B, C ou D.")

    sulfur_level = str(sulfur_level).lower().strip()
    if sulfur_level not in {"baixo", "alto"}:
        raise ValueError("Enxofre deve ser 'baixo' ou 'alto'.")

    sigma_ysa = calcular_sigma_ysa(sigma_msys_mpa)

    if sulfur_level == "baixo":
        coeficiente = {
            "A": -18.9,
            "B": -40.1,
            "C": -61.2,
            "D": -75.6,
        }[material]
        t0_c = coeficiente + 0.0958 * sigma_ysa
        t0_f = (t0_c * 9 / 5) + 32
        sulfur_label = "baixo (<= 0.01%)"
    else:
        coeficiente = {
            "A": -14.8,
            "B": -36.0,
            "C": -57.1,
            "D": -71.4,
        }[material]
        t0_c = coeficiente + 0.1021 * sigma_ysa
        t0_f = (t0_c * 9 / 5) + 32
        sulfur_label = "alto (> 0.01%)"

    return {
        "material": material,
        "sulfur_level": sulfur_level,
        "sulfur_label": sulfur_label,
        "sigma_msys_mpa": sigma_msys_mpa,
        "sigma_ysa_mpa": sigma_ysa,
        "C_T0_C": coeficiente,
        "T0_C": t0_c,
        "T0_F": t0_f,
    }


def calcular_kjc_median(t_c: float, t0_c: float):
    """Calcula KJc(median) usando a equação exponencial do item 9F.4.3."""
    delta_t = t_c - t0_c
    kjc_mpa_m = 30 + 70 * math.exp(0.0190 * delta_t)
    kjc_ksi_sqrt_in = 27 + 64 * math.exp(0.0106 * delta_t)
    return {
        "T_C": t_c,
        "T0_C": t0_c,
        "delta_T_C": delta_t,
        "KJc_median_MPa_sqrt_m": kjc_mpa_m,
        "KJc_median_ksi_sqrt_in": kjc_ksi_sqrt_in,
    }


def calcular_fat_stat(c_mm: float, pf: float) -> float:
    """Calcula o fator estatístico fat_stat usando L = 2*c, com L <= 100 mm apenas para tenacidade."""
    if c_mm <= 0:
        raise ValueError("c deve ser maior que zero.")
    if pf <= 0 or pf >= 1:
        raise ValueError("pf deve estar entre 0 e 1.")

    l_mm = 2.0 * c_mm
    l_mm = min(l_mm, 100.0)
    fat_stat = 1.0 / (1.0 - pf)
    fat_stat = math.log(fat_stat)
    fat_stat = fat_stat * (25.0 / l_mm)
    fat_stat = fat_stat ** 0.25
    return fat_stat


def calcular_kmedian_l(t_c: float, t0_c: float, c_mm: float, pf: float) -> float:
    """Calcula KmedianL conforme a expressão do exemplo anexo, usando L = 2*c."""
    delta_t = t_c - t0_c
    fat_stat = calcular_fat_stat(c_mm, pf)
    kmedian_l = ((20.0 + (11.0 + (77.0 * math.exp(0.019 * delta_t)))) * fat_stat) * 1.098
    return kmedian_l


def calcular_sigma_ref_rpsce1(
    pb_mpa: float,
    pm_mpa: float,
    a_mm: float,
    c_mm: float,
    t_mm: float,
    w_mm: float,
    bending_restraint: bool,
) -> dict[str, float | str]:
    """Calcula σref para o caso 9C.3.4 (RPSCE1)."""
    if a_mm <= 0 or c_mm <= 0 or t_mm <= 0 or w_mm <= 0:
        raise ValueError("a, c, t e W devem ser maiores que zero.")

    if w_mm >= c_mm + t_mm:
        alpha = (a_mm / t_mm) / (1.0 + (t_mm / c_mm))
        alpha_formula = "W >= c + t"
    else:
        alpha = (a_mm / t_mm) * (c_mm / w_mm)
        alpha_formula = "W < c + t"

    g = 1.0 - 20.0 * ((a_mm / (2.0 * c_mm)) ** 0.75) * (alpha ** 3)
    denominador = 3.0 * (1.0 - alpha) ** 2

    if denominador <= 0:
        raise ValueError("A geometria resultou em α >= 1; verifique a, c, t e W.")

    if bending_restraint:
        termo = g * pb_mpa
        sigma_ref = (termo + math.sqrt(termo ** 2 + 9.0 * pm_mpa ** 2 * (1.0 - alpha) ** 2)) / denominador
        restraint_label = "With bending restraint"
    else:
        termo = pb_mpa + 3.0 * pm_mpa * alpha
        sigma_ref = (termo + math.sqrt(termo ** 2 + 9.0 * pm_mpa ** 2 * (1.0 - alpha) ** 2)) / denominador
        restraint_label = "Negligible bending restraint"

    return {
        "sigma_ref_mpa": sigma_ref,
        "alpha": alpha,
        "g": g,
        "alpha_formula": alpha_formula,
        "restraint_label": restraint_label,
    }


def calcular_k1(pb_mpa: float, pm_mpa: float, pc_mpa: float, a_mm: float, c_mm: float) -> dict[str, float]:
    """Calcula Q e K1 para Mm = Mb = 1, usando a e c em milímetros."""
    if a_mm <= 0 or c_mm <= 0:
        raise ValueError("a e c devem ser maiores que zero.")

    razao_a_c = a_mm / c_mm
    if razao_a_c <= 1.0:
        q = 1.0 + 1.464 * razao_a_c ** 1.65
        q_formula = "a/c <= 1"
    else:
        q = 1.0 + 1.464 * (c_mm / a_mm) ** 1.65
        q_formula = "a/c > 1"

    k1 = (pm_mpa + pc_mpa + pb_mpa) * math.sqrt(math.pi * a_mm / q)
    return {"Q": q, "K1_MPa_sqrt_mm": k1, "Q_formula": q_formula}


def main():
    st.set_page_config(page_title="Fracture Mechanics app", layout="wide")
    st.markdown(
        """
        <style>
        .block-container {
            padding-top: 1rem;
        }
        </style>
        """,
        unsafe_allow_html=True,
    )
    st.title("Fracture Mechanics app")
    st.caption("Fórmula baseada no material (A/B/C/D), enxofre, σmsys, temperatura T, L e pf")

    col_input, col_visual, col_result = st.columns(
        [1.5, 1.15, 1.35], gap="small", vertical_alignment="top"
    )

    with col_input:
        with st.container():
            st.markdown("### Material")
            material_col, sulfur_col, sigma_col = st.columns(3)
            with material_col:
                material = st.selectbox("Curva", ["A", "B", "C", "D"])
            with sulfur_col:
                sulfur_level = st.selectbox("Enxofre", ["baixo", "alto"])
            with sigma_col:
                sigma_msys_mpa = st.number_input("σmsys (MPa)", min_value=0.0, max_value=1000.0, value=220.0, step=1.0)

            st.markdown("### Trinca")
            temperature_col, crack_col, pf_col = st.columns(3)
            with temperature_col:
                temperatura_t_c = st.number_input("Temperatura T (°C)", min_value=-200.0, max_value=500.0, value=100.0, step=1.0)
            with crack_col:
                c_mm = st.number_input("c (mm)", min_value=0.1, max_value=1000.0, value=11.0, step=1.0)
            with pf_col:
                pf = st.number_input("pf", min_value=0.001, max_value=0.999, value=0.05, step=0.001, format="%.3f")

            sigma_ref_geometry = st.selectbox(
                "Equação para tensão de referencia",
                [SIGMA_REF_GEOMETRY],
            )
            k1_geometry = st.selectbox(
                "Equação de K1",
                [
                    "9B.3.4 Plate – Surface Crack, Semi-Elliptical Shape, Through-wall Membrane and Bending Stress (KPSCE1)",
                ],
            )

            st.markdown("### Tensão de referência")
            pb_col, pm_col, pc_col, crack_depth_col, thickness_col = st.columns(5)
            with pb_col:
                pb_mpa = st.number_input("Pb (MPa)", min_value=0.0, max_value=10000.0, value=30.0, step=1.0)
            with pm_col:
                pm_mpa = st.number_input("Pm (MPa)", min_value=0.0, max_value=10000.0, value=20.0, step=1.0)
            with pc_col:
                pc_mpa = st.number_input("Pc (MPa)", min_value=0.0, max_value=10000.0, value=0.0, step=1.0)
            with crack_depth_col:
                a_mm = st.number_input("a (mm)", min_value=0.001, max_value=1000.0, value=10.0, step=1.0)
            with thickness_col:
                t_mm = st.number_input("t (mm)", min_value=0.001, max_value=1000.0, value=25.0, step=1.0)

            width_col, yield_col, restraint_col = st.columns(3)
            with width_col:
                w_mm = st.number_input("W (mm)", min_value=0.001, max_value=1000.0, value=1000.0, step=1.0)
            with yield_col:
                sigma_y_mpa = st.number_input("σy (MPa)", min_value=0.001, max_value=10000.0, value=250.0, step=1.0)
            with restraint_col:
                bending_restraint = st.checkbox("With bending restraint", value=True)

            st.button("Calcular")
            calcular = True

    sigma_ref_resultado = None
    load_ratio = None
    k1_resultado = None
    resultado = None
    kmedian_l = None
    kr = None
    if calcular:
        try:
            sigma_ref_resultado = calcular_sigma_ref_rpsce1(
                pb_mpa, pm_mpa, a_mm, c_mm, t_mm, w_mm, bending_restraint
            )
            load_ratio = sigma_ref_resultado["sigma_ref_mpa"] / sigma_y_mpa
            if k1_geometry == "9B.3.4 Plate – Surface Crack, Semi-Elliptical Shape, Through-wall Membrane and Bending Stress (KPSCE1)":
                k1_resultado = calcular_k1(pb_mpa, pm_mpa, pc_mpa, a_mm, c_mm)
            else:
                raise ValueError("Geometria ainda não implementada para K1.")

            resultado = calcular_t0(material, sulfur_level, sigma_msys_mpa)
            kmedian_l = calcular_kmedian_l(temperatura_t_c, resultado["T0_C"], c_mm, pf)
            kr = k1_resultado["K1_MPa_sqrt_mm"] / kmedian_l
        except ValueError as error:
            st.error(f"Dados da tensão de referência inválidos: {error}")
            return

    grafico_data = pd.DataFrame({"Lr": LR_TABLE, "Kr": KR_TABLE})
    grafico_linha = (
        alt.Chart(grafico_data)
        .mark_line()
        .encode(
            x=alt.X("Lr:Q", title="Lr", scale=alt.Scale(domain=[0, 1.2])),
            y=alt.Y("Kr:Q", title="Kr", scale=alt.Scale(domain=[0, 1.2])),
            tooltip=[alt.Tooltip("Lr:Q", format=".4f"), alt.Tooltip("Kr:Q", format=".4f")],
        )
        .properties(title="Failure Assessment Diagram", width=420, height=300)
    )
    grafico = grafico_linha
    if load_ratio is not None and kr is not None:
        ponto_data = pd.DataFrame({"Lr": [load_ratio], "Kr": [kr]})
        ponto = alt.Chart(ponto_data).mark_point(size=100, color="red").encode(
            x="Lr:Q",
            y="Kr:Q",
            tooltip=[alt.Tooltip("Lr:Q", format=".4f"), alt.Tooltip("Kr:Q", format=".4f")],
        )
        grafico = alt.layer(grafico_linha, ponto)

    with col_visual:
        st.image("figuraC.png.png", width=420)
        st.altair_chart(grafico, width="content")

    if calcular:
        l_efetivo_mm = min(2.0 * c_mm, 100.0)

        with col_result:
            st.markdown("**MEMORIA DE CALCULO**")
            st.markdown("**9F.4.3 Fracture Toughness Master Curve**")
            st.code(
                f"""T0                         = {resultado['T0_C']:.1f} °C
L efetivo                  = {l_efetivo_mm:.1f} mm
KmedianL                   = {kmedian_l:.2f} MPa√m""",
                language="text",
            )

            st.markdown("**TENSAO DE REFERENCIA**")
            st.code(
                f"""Pb                         = {pb_mpa:.2f} MPa
Pm                         = {pm_mpa:.2f} MPa
Pc                         = {pc_mpa:.2f} MPa
sigma_y                    = {sigma_y_mpa:.2f} MPa
sigma_ref                  = {sigma_ref_resultado['sigma_ref_mpa']:.2f} MPa
Load Ratio (Lr)            = {load_ratio:.4f}
Kr                         = {kr:.4f} (K1 / KmedianL)
alpha                      = {sigma_ref_resultado['alpha']:.4f} ({sigma_ref_resultado['alpha_formula']})
g                          = {sigma_ref_resultado['g']:.4f}
Restricao                  = {sigma_ref_resultado['restraint_label']}""",
                language="text",
            )

            st.markdown("**EQUACAO PARA TENSAO DE REFERENCIA**")
            st.code(sigma_ref_geometry, language="text")

            st.markdown("**EQUACAO DE K1**")
            st.code(k1_geometry, language="text")

            st.markdown("**FATOR DE INTENSIDADE DE TENSAO - KPSCE1**")
            st.code(
                f"""Mm                         = 1.0000
Mb                         = 1.0000
Q                          = {k1_resultado['Q']:.4f} ({k1_resultado['Q_formula']})
K1                         = {k1_resultado['K1_MPa_sqrt_mm']:.1f} MPa√mm""",
                language="text",
            )


if __name__ == "__main__":
    main()