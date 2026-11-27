"""Gera um caso twoPhaseEulerFoam 2D axissimetrico (cunha) de pluma de bolhas de ar em agua.

Uso: python3 gerar_caso.py DESTINO --mdot 10 --H 100 [--R 60 --r0 1 --fino 0.25 --grosso 0.5]

Dominio: coluna d'agua de altura H, camada de ar Ha acima, raio R. Ar injetado por um disco
de raio r0 no fundo (centro), com fracao volumetrica a_in e velocidade calculada para dar a
vazao massica mdot (kg/s, no dominio 360 graus).
"""
import argparse
import math
import os

G, RHO_W, P_TOP, T_K, MW_AR, R_U = 9.81, 1027.0, 1e5, 288.0, 0.0289, 8.314
TETA = math.radians(2.5)

CAB = """FoamFile
{{
    version     2.0;
    format      ascii;
    class       {classe};
    object      {obj};
}}
"""


def escreve(caso, rel, texto, classe="dictionary"):
    p = os.path.join(caso, rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(CAB.format(classe=classe, obj=os.path.basename(rel)) + texto)


def campo(caso, nome, dim, interno, bcs, classe="volScalarField"):
    """bcs: dict patch -> corpo; acrescenta cunhas e eixo."""
    corpo = "".join(f"    {k}\n    {{\n{v}    }}\n" for k, v in bcs.items())
    corpo += "    \"(frente|tras)\"\n    {\n        type wedge;\n    }\n"
    corpo += "    eixo\n    {\n        type empty;\n    }\n"
    escreve(caso, f"0/{nome}", f"dimensions {dim};\ninternalField {interno};\nboundaryField\n{{\n{corpo}}}\n", classe)


def bc(tipo, **kw):
    s = f"        type {tipo};\n"
    for k, v in kw.items():
        s += f"        {k} {v};\n"
    return s


def _n_graded(L, dx0, dx1):
    """Numero de celulas e razao ultima/primeira para a primeira celula ficar ~ dx0."""
    razao = max(dx1 / dx0, 1.05)
    n = 4
    while n < 500:
        q = razao ** (1 / (n - 1))
        if L * (q - 1) / (q**n - 1) <= dx0 * 1.05:
            return n, razao
        n += 1
    return n, razao


def gera(caso, mdot, H, R=60.0, Ha=5.0, r0=1.0, a_in=0.5, fino=0.25, grosso=0.5,
         d0=4e-3, t_fim=600.0, t_media=300.0, n_proc=1,
         dt_escrita=5.0, max_dt=0.05, n_outer=3, dx=None, r_pluma=None,
         dz=None, rho_w=None, turb="mixture"):
    rho_w = RHO_W if rho_w is None else rho_w
    p_fundo = P_TOP + rho_w * G * H
    rho_g = p_fundo * MW_AR / (R_U * T_K)
    w_in = mdot / (a_in * rho_g * math.pi * r0**2)

    # malha: blocos radiais. Com dx e r_pluma, celulas uniformes dx ate r_pluma
    # e so depois o estiramento ate R. Sem isso, o comportamento antigo: [0,r0] e [r0,R].
    # Vertical: colunas altas (>12 m) mantem o bloco grosso embaixo e fino nos
    # ultimos 10 m. Com dz, ou em bacias rasas, a coluna inteira fica uniforme.
    if dz is None and H > 12.0:
        Ys = [0.0, H - 10.0, H + Ha]
        ny = [round((H - 10.0) / grosso), round((10.0 + Ha) / fino)]
    else:
        dz_w = fino if dz is None else dz
        Ys = [0.0, H, H + Ha]
        ny = [max(4, round(H / dz_w)), max(2, round(Ha / dz_w))]
    if dx is None:
        Rs = [0.0, r0, R]
        nr0 = max(2, round(r0 / (fino * 0.8)))
        dr0 = r0 / nr0
        n_ext, q_ult = _n_graded(R - r0, dr0, 1.5)
        nr, gx = [nr0, n_ext], [1.0, q_ult]
    else:
        r_pluma = r0 if r_pluma is None else r_pluma
        Rs = [0.0, r0]
        nr = [max(2, round(r0 / dx))]
        gx = [1.0]
        if r_pluma > r0 + dx:
            Rs.append(r_pluma)
            nr.append(max(2, round((r_pluma - r0) / dx)))
            gx.append(1.0)
        Rs.append(R)
        dx_ult = max(4 * dx, min(1.5, 0.25 * (R - Rs[-2])))
        n_ext, q_ult = _n_graded(R - Rs[-2], dx, dx_ult)
        nr.append(n_ext)
        gx.append(q_ult)

    vid, verts = {}, []

    def v(i, j, lado):
        r = Rs[i]
        k = (i, j, 0 if i == 0 else lado)
        if k not in vid:
            vid[k] = len(verts)
            z = 0.0 if i == 0 else (-1 if lado < 0 else 1) * r * math.sin(TETA)
            verts.append((r * math.cos(TETA), Ys[j], z))
        return vid[k]

    B = lambda i, j: v(i, j, -1)
    F = lambda i, j: v(i, j, +1)
    nb = len(Rs) - 1
    blocos = []
    for j in range(2):
        for i in range(nb):
            blocos.append(f"    hex ({B(i,j)} {B(i+1,j)} {B(i+1,j+1)} {B(i,j+1)} "
                          f"{F(i,j)} {F(i+1,j)} {F(i+1,j+1)} {F(i,j+1)}) ({nr[i]} {ny[j]} 1) "
                          f"simpleGrading ({gx[i]:.4f} 1 1)")
    face = lambda a, b, c, d: f"            ({a} {b} {c} {d})\n"
    pat = {
        "entrada patch": face(B(0, 0), B(1, 0), F(1, 0), F(0, 0)),
        "fundo wall": "".join(face(B(i, 0), B(i + 1, 0), F(i + 1, 0), F(i, 0)) for i in range(1, nb)),
        "lateral wall": "".join(face(B(nb, j), B(nb, j + 1), F(nb, j + 1), F(nb, j)) for j in range(2)),
        "topo patch": "".join(face(B(i, 2), F(i, 2), F(i + 1, 2), B(i + 1, 2)) for i in range(nb)),
        "frente wedge": "".join(face(F(i, j), F(i + 1, j), F(i + 1, j + 1), F(i, j + 1)) for i in range(nb) for j in range(2)),
        "tras wedge": "".join(face(B(i, j), B(i, j + 1), B(i + 1, j + 1), B(i + 1, j)) for i in range(nb) for j in range(2)),
        "eixo empty": "".join(face(B(0, j), B(0, j + 1), F(0, j + 1), F(0, j)) for j in range(2)),
    }
    bound = ""
    for k, faces in pat.items():
        nome, tipo = k.split()
        bound += f"    {nome}\n    {{\n        type {tipo};\n        faces\n        (\n{faces}        );\n    }}\n"
    vs = "".join(f"    ({x:.12f} {y:.12f} {z:.12f})\n" for x, y, z in verts)
    escreve(caso, "system/blockMeshDict",
            f"scale 1;\nvertices\n(\n{vs});\nblocks\n(\n" + "\n".join(blocos) +
            f"\n);\nedges ();\nboundary\n(\n{bound});\nmergePatchPairs ();\n")

    # ---------------- campos iniciais
    # Turbulencia: semente pequena mas viva (k0, l0 = 1 cm) e 10% de intensidade na entrada.
    # Com k = epsilon = 1e-5 o nut ficava ~1e-11, o k-epsilon nao acordava e a pluma virava jato laminar.
    cmu = 0.09
    k0 = 1e-4
    e0 = cmu**0.75 * k0**1.5 / 0.01
    k_in = 1.5 * (0.1 * w_in) ** 2
    e_in = cmu**0.75 * k_in**1.5 / (0.14 * r0)
    k0, e0, k_in, e_in = (f"{v:.4g}" for v in (k0, e0, k_in, e_in))
    vel0 = "uniform (0 0 0)"
    paredes = lambda corpo: {"fundo": corpo, "lateral": corpo}
    campo(caso, "alpha.air", "[0 0 0 0 0 0 0]", "uniform 0", {
        "entrada": bc("fixedValue", value=f"uniform {a_in}"),
        "topo": bc("inletOutlet", phi="phi.air", inletValue="uniform 1", value="uniform 1"),
        **paredes(bc("zeroGradient"))})
    campo(caso, "U.air", "[0 1 -1 0 0 0 0]", vel0, {
        "entrada": bc("fixedValue", value=f"uniform (0 {w_in:.6g} 0)"),
        "topo": bc("pressureInletOutletVelocity", phi="phi.air", value=vel0),
        **paredes(bc("fixedValue", value=vel0))}, "volVectorField")
    campo(caso, "U.water", "[0 1 -1 0 0 0 0]", vel0, {
        "entrada": bc("fixedValue", value=vel0),
        "topo": bc("pressureInletOutletVelocity", phi="phi.water", value=vel0),
        **paredes(bc("fixedValue", value=vel0))}, "volVectorField")
    for fase in ("air", "water"):
        campo(caso, f"T.{fase}", "[0 0 0 1 0 0 0]", f"uniform {T_K}", {
            "entrada": bc("fixedValue", value=f"uniform {T_K}"),
            "topo": bc("inletOutlet", phi=f"phi.{fase}", inletValue=f"uniform {T_K}", value=f"uniform {T_K}"),
            **paredes(bc("zeroGradient"))})
        for nome, dim, val, v_in, parede in (
                ("k", "[0 2 -2 0 0 0 0]", k0, k_in, bc("kqRWallFunction", value=f"uniform {k0}")),
                ("epsilon", "[0 2 -3 0 0 0 0]", e0, e_in, bc("epsilonWallFunction", value=f"uniform {e0}"))):
            campo(caso, f"{nome}.{fase}", dim, f"uniform {val}", {
                "entrada": bc("fixedValue", value=f"uniform {v_in}"),
                "topo": bc("inletOutlet", phi=f"phi.{fase}", inletValue=f"uniform {val}", value=f"uniform {val}"),
                **paredes(parede)})
        campo(caso, f"nut.{fase}", "[0 2 -1 0 0 0 0]", "uniform 0", {
            "entrada": bc("calculated", value="uniform 0"), "topo": bc("calculated", value="uniform 0"),
            **paredes(bc("nutkWallFunction", value="uniform 0"))})
        campo(caso, f"alphat.{fase}", "[1 -1 -1 0 0 0 0]", "uniform 0", {
            "entrada": bc("calculated", value="uniform 0"), "topo": bc("calculated", value="uniform 0"),
            **paredes(bc("compressible::alphatWallFunction", Prt="0.85", value="uniform 0"))})
    for nome, dim, val, v_in in (("km", "[0 2 -2 0 0 0 0]", k0, k_in), ("epsilonm", "[0 2 -3 0 0 0 0]", e0, e_in)):
        campo(caso, nome, dim, f"uniform {val}", {
            "entrada": bc("fixedValue", value=f"uniform {v_in}"),
            "topo": bc("inletOutlet", phi="phim", inletValue=f"uniform {val}", value=f"uniform {val}"),
            **paredes(bc("zeroGradient"))})
    campo(caso, "Theta", "[0 2 -2 0 0 0 0]", "uniform 0", {
        "entrada": bc("fixedValue", value="uniform 1e-7"),
        "topo": bc("inletOutlet", inletValue="uniform 1e-7", value="uniform 1e-7"),
        **paredes(bc("zeroGradient"))})
    campo(caso, "p", "[1 -1 -2 0 0 0 0]", f"uniform {P_TOP}", {
        k: bc("calculated", value=f"uniform {P_TOP}") for k in ("entrada", "topo", "fundo", "lateral")})
    campo(caso, "p_rgh", "[1 -1 -2 0 0 0 0]", f"uniform {P_TOP}", {
        "entrada": bc("fixedFluxPressure", value=f"uniform {P_TOP}"),
        "topo": bc("prghPressure", p=f"uniform {P_TOP}", value=f"uniform {P_TOP}"),
        **paredes(bc("fixedFluxPressure", value=f"uniform {P_TOP}"))})

    # ---------------- constant
    escreve(caso, "constant/g", "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n",
            "uniformDimensionedVectorField")
    # turb "mixture": mixtureKEpsilon nas duas fases (padrao antigo).
    # turb "lahey": LaheyKEpsilon na agua (k-epsilon com turbulencia induzida pelas bolhas), ar laminar.
    for fase in ("air", "water"):
        if turb == "lahey" and fase == "air":
            txt = "simulationType laminar;\n"
        else:
            modelo = "LaheyKEpsilon" if turb == "lahey" else "mixtureKEpsilon"
            txt = f"simulationType RAS;\nRAS\n{{\n    RASModel {modelo};\n    turbulence on;\n    printCoeffs on;\n}}\n"
        escreve(caso, f"constant/turbulenceProperties.{fase}", txt)
    escreve(caso, "constant/thermophysicalProperties.air", f"""thermoType
{{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}}
mixture
{{
    specie {{ molWeight {MW_AR*1000}; }}
    thermodynamics {{ Cp 1007; Hf 0; }}
    transport {{ mu 1.84e-05; Pr 0.7; }}
}}
""")
    escreve(caso, "constant/thermophysicalProperties.water", f"""thermoType
{{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState perfectFluid; specie specie; energy sensibleInternalEnergy;
}}
mixture
{{
    specie {{ molWeight 18; }}
    equationOfState {{ R 3000; rho0 {rho_w}; }}
    thermodynamics {{ Cv 4195; Hf 0; }}
    transport {{ mu 1.2e-3; Pr 8; }}
}}
""")
    par = lambda corpo: f"    (air in water)\n    {{\n{corpo}    }}\n    (water in air)\n    {{\n{corpo}    }}\n"
    escreve(caso, "constant/phaseProperties", f"""phases (air water);
air
{{
    diameterModel isothermal;
    isothermalCoeffs {{ d0 {d0}; p0 {P_TOP}; }}
    residualAlpha 1e-6;
}}
water
{{
    diameterModel constant;
    constantCoeffs {{ d 1e-4; }}
    residualAlpha 1e-6;
}}
blending
{{
    default
    {{
        type linear;
        maxFullyDispersedAlpha.air 0.3;
        maxPartlyDispersedAlpha.air 0.5;
        maxFullyDispersedAlpha.water 0.3;
        maxPartlyDispersedAlpha.water 0.5;
    }}
}}
sigma ( (air and water) 0.07 );
aspectRatio
(
{par("        type constant;\n        E0 1.0;\n")});
drag
(
{par("        type SchillerNaumann;\n        residualRe 1e-3;\n        swarmCorrection { type none; }\n")}    (air and water)
    {{
        type segregated; m 0.5; n 8;
        swarmCorrection {{ type none; }}
    }}
);
virtualMass
(
{par("        type constantCoefficient;\n        Cvm 0.5;\n")});
heatTransfer
(
{par("        type RanzMarshall;\n        residualAlpha 1e-4;\n")});
lift ();
wallLubrication ();
turbulentDispersion
(
    (air in water)
    {{
        type Burns;
        sigma 0.9;
        residualAlpha 1e-4;
    }}
);
pMin 10000;
""")

    # ---------------- system
    escreve(caso, "system/controlDict", f"""application twoPhaseEulerFoam;
startFrom latestTime;
startTime 0;
stopAt endTime;
endTime {t_fim};
deltaT 0.001;
writeControl adjustableRunTime;
writeInterval {dt_escrita};
purgeWrite 0;
writeFormat ascii;
writePrecision 8;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable yes;
adjustTimeStep yes;
maxCo 0.5;
maxDeltaT {max_dt};
""")
    escreve(caso, "system/fvSchemes", r"""ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,alpha.air) Gauss vanLeer;
    div(phir,alpha.air) Gauss vanLeer;
    "div\(alphaRhoPhi.*,U.*\)" Gauss limitedLinearV 1;
    "div\(phi.*,U.*\)" Gauss limitedLinearV 1;
    "div\(alphaRhoPhi.*,(h|e).*\)" Gauss limitedLinear 1;
    "div\(alphaRhoPhi.*,K.*\)" Gauss limitedLinear 1;
    "div\(alphaPhi.*,p\)" Gauss limitedLinear 1;
    "div\(alphaRhoPhi.*,(k|epsilon).*\)" Gauss limitedLinear 1;
    "div\(phim,(k|epsilon)m\)" Gauss limitedLinear 1;
    "div\(\(\(\(alpha.*\*thermo:rho.*\)\*nuEff.*\)\*dev2\(T\(grad\(U.*\)\)\)\)\)" Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
""")
    escreve(caso, "system/fvSolution", ("""solvers
{
    alpha.air { nAlphaCorr 1; nAlphaSubCycles 2; }
    p_rgh { solver GAMG; smoother DIC; tolerance 1e-8; relTol 0.01; }
    p_rghFinal { $p_rgh; relTol 0; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0; minIter 1; }
    "(e|h).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0; minIter 1; }
    "(k|epsilon|Theta).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0; minIter 1; }
}
PIMPLE { nOuterCorrectors NOUTER; nCorrectors NCORR; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
""").replace("NOUTER", str(n_outer)).replace("NCORR", "2" if n_outer == 1 else "1"))
    escreve(caso, "system/setFieldsDict", f"""defaultFieldValues ( volScalarFieldValue alpha.air 0 );
regions
(
    boxToCell
    {{
        box (-1 {H} -100) ({R+1} {H+Ha+1} 100);
        fieldValues ( volScalarFieldValue alpha.air 1 );
    }}
);
""")
    escreve(caso, "system/decomposeParDict",
            f"numberOfSubdomains {n_proc};\nmethod scotch;\n")
    with open(os.path.join(caso, "parametros.txt"), "w") as f:
        f.write(f"mdot_kg_s {mdot}\nH_m {H}\nR_m {R}\nHa_m {Ha}\nr0_m {r0}\na_in {a_in}\n"
                f"w_in_m_s {w_in:.6g}\nrho_g_fundo {rho_g:.4f}\nrho_w {rho_w}\nd0_m {d0}\n"
                f"celulas {sum(nr) * sum(ny)}\nt_fim {t_fim}\nt_media {t_media}\n")
    return w_in


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("caso")
    ap.add_argument("--mdot", type=float, default=10.0)
    ap.add_argument("--H", type=float, default=100.0)
    ap.add_argument("--R", type=float, default=60.0)
    ap.add_argument("--r0", type=float, default=1.0)
    ap.add_argument("--fino", type=float, default=0.25)
    ap.add_argument("--grosso", type=float, default=0.5)
    ap.add_argument("--t_fim", type=float, default=600.0)
    ap.add_argument("--t_media", type=float, default=300.0)
    ap.add_argument("--np", type=int, default=1)
    ap.add_argument("--dt_escrita", type=float, default=5.0)
    ap.add_argument("--max_dt", type=float, default=0.05)
    ap.add_argument("--n_outer", type=int, default=3)
    ap.add_argument("--dx", type=float, default=None, help="tamanho radial uniforme na regiao da pluma")
    ap.add_argument("--r_pluma", type=float, default=None, help="raio ate onde a malha fica com tamanho dx")
    ap.add_argument("--dz", type=float, default=None, help="tamanho vertical uniforme na coluna e no ar")
    ap.add_argument("--d0", type=float, default=4e-3)
    ap.add_argument("--Ha", type=float, default=5.0)
    ap.add_argument("--a_in", type=float, default=0.5)
    ap.add_argument("--rho", type=float, default=1027.0, help="densidade da agua")
    ap.add_argument("--turb", choices=("mixture", "lahey"), default="mixture")
    a = ap.parse_args()
    w = gera(a.caso, a.mdot, a.H, R=a.R, r0=a.r0, fino=a.fino, grosso=a.grosso,
             t_fim=a.t_fim, t_media=a.t_media, n_proc=a.np,
             dt_escrita=a.dt_escrita, max_dt=a.max_dt, n_outer=a.n_outer,
             dx=a.dx, r_pluma=a.r_pluma, dz=a.dz, d0=a.d0, Ha=a.Ha,
             a_in=a.a_in, rho_w=a.rho, turb=a.turb)
    print(f"caso {a.caso}: w_in = {w:.4g} m/s")
    print(open(os.path.join(a.caso, "parametros.txt")).read())
