"""Calculadora Numérica = Python (cálculo) + HTML (interfaz).
Ejecutar:  python servidor.py      (luego abre http://localhost:8000)
Solo necesita matplotlib:  python -m pip install matplotlib
"""
import base64, io, json, math, os, socket, sys, threading, webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from matplotlib.figure import Figure
import motor as M

AQUI = os.path.dirname(os.path.abspath(__file__))
MP, MN, M2, MS, MR, MB = ("Punto Fijo", "Newton-Raphson", "Newton de Segundo Orden", "Secante",
                          "Regula Falsi (Posición Falsa)", "Bisección")
GA, JO, JA, GS = "Gauss con pivotaje", "Jordan con pivotaje", "Jacobi", "Gauss-Seidel"
CFG = dict(
    E=[M.E_ABS, M.E_REL, M.E_POR, M.E_RED, M.E_TRU, M.E_TOD, M.E_PRO, M.E_TAY],
    N=[MP, MN, M2, MS, MR, MB], S=[GA, JO, JA, GS],
    I=[M.I_LIN, M.I_ADE, M.I_ATR, M.I_LAG, M.I_DD], P=[M.P_LIN, M.P_EXP, M.P_POT, M.P_CUA, M.P_SER],
    DF=[M.DF_PRO, M.DF_REG, M.DF_CEN, M.DF_TOD], IT=[M.IT_TRA, M.IT_S13, M.IT_S13E, M.IT_S38])

def png(f):
    b = io.BytesIO(); f.savefig(b, format="png", dpi=110, bbox_inches="tight")
    return base64.b64encode(b.getvalue()).decode()

def tabla(cols, filas): return dict(cols=cols, rows=[[r[0]] + [f"{v:.5f}" for v in r[1:]] for r in filas])

# ------------------------------ módulos ------------------------------
def errores(d):
    t = d["tema"]; g = lambda k: d.get(k, "")
    def n(k, nombre):
        try: return M.numero(g(k))
        except ValueError: raise ValueError(f"Ingrese un número válido en «{nombre}».")
    if t == M.E_PRO:
        if not g("funcion").strip(): raise ValueError("Ingrese la función f(x, y, z).")
        return dict(texto=M.texto_propagacion(g("funcion").strip(), M.parsear_lista(g("valores"), "valores"), M.parsear_lista(g("deltas"), "errores Δ")))
    if t == M.E_TAY:
        if not g("funcion").strip(): raise ValueError("Ingrese la función f(x).")
        try: o = int(g("orden"))
        except ValueError: raise ValueError("El orden n debe ser un entero.")
        return dict(texto=M.texto_taylor(g("funcion").strip(), n("centro", "Centro a"), n("punto", "Evaluar en x"), o))
    real = n("verdadero", "Valor verdadero")
    ap = n("aproximado", "Valor aproximado") if t in (M.E_ABS, M.E_REL, M.E_POR, M.E_TOD) else 0.0
    dec = 0
    if t in (M.E_RED, M.E_TRU, M.E_TOD):
        try: dec = int(g("decimales"))
        except ValueError: raise ValueError("Los decimales deben ser un entero.")
    return dict(texto=M.texto_errores(t, real, ap, dec))

def ecuaciones(d):
    m = d["metodo"]; f = d["f"].strip()
    if not f: raise ValueError("Ingrese la función f(x).")
    try: a = M.numero(d["x0"])
    except ValueError: raise ValueError("Ingrese un valor numérico válido para el valor inicial / extremo izquierdo.")
    tol = M.numero(d["tol"]); lim = int(d["max"])
    if tol <= 0: raise ValueError("La tolerancia debe ser mayor que 0.")
    if lim <= 0: raise ValueError("Las iteraciones deben ser mayores que 0.")
    b = None
    if m in (MS, MR, MB):
        try: b = M.numero(d["x1"])
        except ValueError: raise ValueError("Ingrese un valor numérico válido para el segundo valor / extremo derecho.")
    if m in (MR, MB):
        if a == b: raise ValueError("Los extremos del intervalo deben ser distintos.")
        if a > b: a, b = b, a
    g = None; it = []; pares = []; inter = []
    if m == MP:
        g = d["g"].strip()
        if not g: raise ValueError("Ingrese la función g(x).")
        enc = ["Iteración", "xₙ", "f(xₙ)", "xₙ₊₁", "Error"]; filas, raiz, ok, extra = M.metodo_punto_fijo(f, g, a, tol, lim); it = [r[3] for r in filas]
    elif m in (MN, M2):
        enc = ["Iteración", "xₙ", "f(xₙ)", "xₙ₊₁", "Error"]
        filas, raiz, ok, extra = (M.metodo_newton if m == MN else M.metodo_newton2)(f, a, tol, lim)
        it = [r[1] for r in filas] + ([filas[-1][3]] if filas else [])
    elif m == MS:
        enc = ["Iteración", "xₙ₋₁", "xₙ", "f(xₙ)", "xₙ₊₁", "Error"]; filas, raiz, ok, extra = M.metodo_secante(f, a, b, tol, lim)
        it = [filas[0][1]] if filas else [a]
        for r in filas: pares.append((r[1], r[2])); it.append(r[4])
    else:
        enc = ["Iteración", "xI", "xD", "xM", "f(xM)", "|f(xM)|" if m == MR else "Error"]
        filas, raiz, ok, extra = (M.metodo_regula_falsi if m == MR else M.metodo_biseccion)(f, a, b, tol, lim)
        for r in filas: inter.append((r[1], r[2])); it.append(r[3])
    nota = (f"Convergió en {len(filas)} iteración(es)." if ok else "No se alcanzó la tolerancia.") + ("   " + extra if extra else "")
    fg = M.mostrar_grafico_ecuacion(None, f, m, dict(funcion=f, metodo=m, raiz=raiz, iteraciones=it, pares=pares, intervalos=inter, g=g, a=a, b=b))
    return dict(resultado=f"Raíz aproximada: {raiz:.5f}", nota=nota, fig=png(fg), tabla=tabla(enc, filas))

def sistemas(d):
    m = d["metodo"]; A = M.parsear_matriz(d["M"]); n = len(A)
    if m in (GA, JO):
        pasos, x, det = M.gauss_pivoteo(A) if m == GA else M.jordan_pivoteo(A)
        return dict(resultado="   ".join(f"x{i+1} = {x[i]:.4f}" for i in range(n)), nota=f"Método de {m}.", texto=pasos + f"\nDeterminante de A = {det:.4f}\n")
    tol = float(d["tol"]); lim = int(d["max"])
    if tol <= 0: raise ValueError("La tolerancia debe ser mayor que 0.")
    if lim <= 0: raise ValueError("Las iteraciones deben ser mayores que 0.")
    tx = d["x0"].replace(",", " ").split()
    if tx and len(tx) != n: raise ValueError(f"Ingrese {n} valores iniciales o deje el campo vacío para usar ceros.")
    ini = [float(t) for t in tx] if tx else [0.0] * n
    dom = M.verificar_iterativo(A)
    enc, filas, x, ok = (M.jacobi if m == JA else M.gauss_seidel)(A, ini, tol, lim)
    nota = f"Convergió en {len(filas)-1} iteración(es)." if ok else "No se alcanzó la tolerancia."
    if not dom: nota += "   Aviso: la matriz no es diagonal dominante; la convergencia no está garantizada."
    return dict(resultado="   ".join(f"x{i+1} = {x[i]:.4f}" for i in range(n)), nota=nota, texto=M.tabla_texto(enc, filas))

def interpolacion(d):
    xs, ys = M.parsear_datos(d["D"]); xps = M.parsear_lista(d["xp"], "valores xp"); n = 1
    if d["metodo"] in (M.I_ADE, M.I_ATR, M.I_DD):
        try: n = int(d["orden"])
        except ValueError: raise ValueError("El orden debe ser un entero.")
        if n < 1: raise ValueError("El orden debe ser al menos 1.")
    return dict(texto=M.texto_interpolacion(d["metodo"], xs, ys, xps, n))

def proyecciones(d):
    m = d["metodo"]
    if m == M.P_SER:
        ys = M.parsear_lista(d["D"], "valores de la serie")
        try: per = int(d["p"]) if d["p"].strip() else 0
        except ValueError: raise ValueError("Los períodos a proyectar deben ser un número entero.")
        return dict(texto=M.texto_serie_tiempo(ys, 4, per), fig=png(M.mostrar_grafico_proyeccion(None, m, list(range(1, len(ys) + 1)), ys, [])))
    xs, ys = M.parsear_datos(d["D"]); xp = M.parsear_lista(d["p"], "valores de x") if d["p"].strip() else []
    return dict(texto=M.texto_regresion(m, xs, ys, xp), fig=png(M.mostrar_grafico_proyeccion(None, m, xs, ys, xp)))

def diferenciacion(d):
    f = d["f"].strip()
    if not f: raise ValueError("Ingrese la función f(x).")
    x0 = M.numero_exp(d["x0"]); h = M.numero_exp(d["h"])
    r, nota, texto = M.texto_diferenciacion(d["metodo"], f, x0, h, d.get("exacta", ""))
    return dict(resultado=r, nota=nota, texto=texto)

def integracion(d):
    f = d["f"].strip()
    if not f: raise ValueError("Ingrese la función f(x).")
    a = M.numero_exp(d["a"]); b = M.numero_exp(d["b"])
    n = M.numero_exp(d["n"]) if d["metodo"] != M.IT_S13 else 2
    real = M.numero_exp(d["real"]) if d.get("real", "").strip() else None
    r, nota, texto = M.texto_integracion(d["metodo"], f, a, b, n, real)
    return dict(resultado=r, nota=nota, texto=texto)

def graficador(d):
    ecs = [l.strip() for l in d["e"].splitlines() if l.strip()]
    if not ecs: raise ValueError("Ingrese al menos una ecuación.")
    a, b = M.numero(d["a"]), M.numero(d["b"])
    if not (math.isfinite(a) and math.isfinite(b) and a < b): raise ValueError("El X mínimo debe ser menor que el X máximo.")
    if not d.get("raices"):
        for e in ecs: M.evaluar(e, 0.37)
        return dict(fig=png(M.mostrar_graficador(None, ecs, a, b)))
    fn = ecs[0]; xs = [a + (b - a) * i / 1200 for i in range(1201)]; ys = []
    for x in xs:
        try:
            y = M.evaluar(fn, x); ys.append(y if math.isfinite(y) and abs(y) < 1e9 else float("nan"))
        except Exception: ys.append(float("nan"))
    rs, iv = [], []
    for i in range(1200):
        y1, y2 = ys[i], ys[i + 1]
        if math.isfinite(y1) and math.isfinite(y2):
            if y1 == 0: rs.append(xs[i]); iv.append((max(a, xs[i] - (b - a) / 100), min(b, xs[i] + (b - a) / 100)))
            elif y1 * y2 < 0:
                xr = xs[i] - y1 * (xs[i + 1] - xs[i]) / (y2 - y1)
                if not rs or abs(xr - rs[-1]) > (b - a) / 500: rs.append(xr); iv.append((xs[i], xs[i + 1]))
    f = Figure(figsize=(8.5, 4.6)); ax = f.add_subplot(111)
    ax.plot(xs, ys, color="#1769aa", lw=2, label=f"f(x) = {fn}"); ax.axhline(0, color="black", lw=1); ax.axvline(0, color="#777", lw=.7)
    ax.grid(True, ls=":", alpha=.6); ax.set_title("Análisis de raíces e intervalos")
    if rs:
        ax.scatter(rs, [0] * len(rs), color="#198754", s=55, zorder=5, label="Cruces con X")
        for r in rs: ax.annotate(f"x≈{r:.4g}", (r, 0), xytext=(5, 12), textcoords="offset points", fontsize=8)
    ax.legend(loc="best"); f.tight_layout()
    return dict(fig=png(f), f=fn, nota=("Se analizó la primera ecuación: " + fn) if len(ecs) > 1 else "",
                inter=[dict(txt=f"raíz≈{r:.5g} en [{i[0]:.5g}, {i[1]:.5g}]", xi=f"{i[0]:.5g}", xd=f"{i[1]:.5g}") for r, i in zip(rs, iv)])

API = dict(errores=errores, ecuaciones=ecuaciones, sistemas=sistemas, interpolacion=interpolacion, proyecciones=proyecciones, diferenciacion=diferenciacion, integracion=integracion, graficador=graficador)

class H(BaseHTTPRequestHandler):
    def log_message(self, *a): pass
    def enviar(self, cod, cuerpo, tipo):
        self.send_response(cod); self.send_header("Content-Type", tipo); self.send_header("Content-Length", str(len(cuerpo))); self.end_headers(); self.wfile.write(cuerpo)
    def do_GET(self):
        html = open(os.path.join(AQUI, "index.html"), encoding="utf8").read().replace("__CFG__", json.dumps(CFG, ensure_ascii=False))
        self.enviar(200, html.encode("utf8"), "text/html; charset=utf-8")
    def do_POST(self):
        try:
            d = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            r = API[self.path.strip("/")](d)
        except ValueError as e: r = dict(error=str(e))
        except OverflowError: r = dict(error="El método diverge (desbordamiento numérico).")
        except ZeroDivisionError: r = dict(error="División entre cero durante el cálculo.")
        except Exception: r = dict(error="Revise la función y los datos ingresados.")
        self.enviar(200, json.dumps(r, ensure_ascii=False).encode("utf8"), "application/json; charset=utf-8")

def ip_local():
    try:
        s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM); s.connect(("8.8.8.8", 80)); ip = s.getsockname()[0]; s.close(); return ip
    except Exception: return "TU-IP"

if __name__ == "__main__":
    en_nube = "PORT" in os.environ          # los hostings (Render, etc.) definen PORT
    puerto = int(os.environ.get("PORT", sys.argv[1] if len(sys.argv) > 1 else 8000))
    if en_nube: print(f"Calculadora en línea, puerto {puerto}")
    else:
        print(f"\n  Calculadora lista.\n  En esta PC:  http://localhost:{puerto}\n  En el celular (misma Wi-Fi):  http://{ip_local()}:{puerto}\n  Cerrar: Ctrl + C\n")
        threading.Timer(1, lambda: webbrowser.open(f"http://localhost:{puerto}")).start()
    ThreadingHTTPServer(("0.0.0.0", puerto), H).serve_forever()
