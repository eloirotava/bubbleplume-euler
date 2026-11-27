"""Leitura minima de casos OpenFOAM em ASCII (malha polyMesh e campos volScalar/volVector).

Dispensa function objects e ParaView: funciona igual em qualquer versao do OpenFOAM.
"""
import os
import re
import numpy as np


def _lista(texto, ini):
    """Retorna o miolo '( ... )' de uma lista OpenFOAM a partir da posicao ini."""
    m = re.compile(r"(\d+)\s*\(").search(texto, ini)
    n = int(m.group(1))
    a = m.end()
    nivel, i = 1, a
    while nivel:
        c = texto[i]
        nivel += (c == "(") - (c == ")")
        i += 1
    return n, texto[a:i - 1]


def _arquivo(p):
    with open(p) as f:
        t = f.read()
    return t[t.index("}", t.index("FoamFile")) + 1:]


def centros(caso):
    """Centros aproximados das celulas (media dos vertices) -> array (n, 3)."""
    pm = os.path.join(caso, "constant", "polyMesh")
    _, s = _lista(_arquivo(os.path.join(pm, "points")), 0)
    pts = np.array(s.replace("(", " ").replace(")", " ").split(), float).reshape(-1, 3)
    _, s = _lista(_arquivo(os.path.join(pm, "faces")), 0)
    faces = [list(map(int, f.split())) for f in re.findall(r"\d+\(([^)]*)\)", s)]
    _, s = _lista(_arquivo(os.path.join(pm, "owner")), 0)
    dono = np.array(s.split(), int)
    _, s = _lista(_arquivo(os.path.join(pm, "neighbour")), 0)
    viz = np.array(s.split(), int)
    nc = max(dono.max(), viz.max()) + 1
    vert = [set() for _ in range(nc)]
    for i, f in enumerate(faces):
        vert[dono[i]].update(f)
        if i < len(viz):
            vert[viz[i]].update(f)
    return np.array([pts[list(v)].mean(0) for v in vert])


def campo(caso, tempo, nome, nc):
    t = _arquivo(os.path.join(caso, tempo, nome))
    i = t.index("internalField")
    cab = t[i:i + 80]
    if "nonuniform" not in cab:
        m = re.search(r"uniform\s+(\(([^)]*)\)|[-\d.eE+]+)", cab)
        if m.group(2) is not None:
            return np.tile(np.array(m.group(2).split(), float), (nc, 1))
        return np.full(nc, float(m.group(1)))
    _, s = _lista(t, i)
    if "List<vector>" in cab:
        return np.array(s.replace("(", " ").replace(")", " ").split(), float).reshape(-1, 3)
    return np.array(s.split(), float)


def tempos(caso):
    out = []
    for d in os.listdir(caso):
        try:
            out.append((float(d), d))
        except ValueError:
            pass
    return [d for _, d in sorted(out)]


def media(caso, nomes, t_ini, t_fim=np.inf):
    """Media temporal simples dos instantes gravados em [t_ini, t_fim]."""
    C = centros(caso)
    sel = [d for d in tempos(caso) if t_ini <= float(d) <= t_fim]
    acc = {n: 0.0 for n in nomes}
    for d in sel:
        for n in nomes:
            acc[n] = acc[n] + campo(caso, d, n, len(C))
    return C, {n: v / max(len(sel), 1) for n, v in acc.items()}, sel
