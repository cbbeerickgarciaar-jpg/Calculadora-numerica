"""Motor de cálculo (tomado de tu calculadora original, sin Tkinter)."""
import math
import re


# =====================================================================
# Funciones matemáticas auxiliares
# =====================================================================

NOMBRES = r"sin|cos|tan|exp|log10|log|ln|sqrt|abs|pi"


def preparar_funcion(funcion):
    """Acepta ^ como potencia y multiplicación implícita: 2x -> 2*x,
    3sin(x) -> 3*sin(x), (x+1)(x-1) -> (x+1)*(x-1), xy -> x*y."""
    funcion = funcion.replace("^", "**").replace(",", ".")
    siguiente = r"(?=\(|[xyzw]|" + NOMBRES + r")"
    funcion = re.sub(r"(?<![A-Za-z_\d.])(\d+\.?\d*)\s*" + siguiente,
                     r"\1*", funcion)
    funcion = re.sub(r"(\))\s*" + siguiente, r"\1*", funcion)
    funcion = re.sub(r"(?<![A-Za-z_])([xyzw])\s*" + siguiente,
                     r"\1*", funcion)
    return funcion


def numero(texto):
    """Convierte texto a float aceptando coma o punto decimal."""
    return float(texto.strip().replace(",", "."))


def evaluar_vars(funcion, valores):
    """Evalúa una función de varias variables. valores = {'x': 1, ...}"""
    try:
        funciones = {
            "sin": math.sin,
            "cos": math.cos,
            "tan": math.tan,
            "exp": math.exp,
            "log": math.log,
            "ln": math.log,
            "log10": math.log10,
            "sqrt": math.sqrt,
            "pi": math.pi,
            "e": math.e,
            "abs": abs
        }
        return eval(preparar_funcion(funcion), {"__builtins__": {}},
                    {**funciones, **valores})
    except Exception:
        raise ValueError("La función ingresada no es válida.")


def evaluar(funcion, x):
    return evaluar_vars(funcion, {"x": x})


def derivada(funcion, x):
    h = 0.000001
    return (evaluar(funcion, x + h) -
            evaluar(funcion, x - h)) / (2 * h)


def derivada2(funcion, x):
    h = 0.0001
    return (evaluar(funcion, x + h) -
            2 * evaluar(funcion, x) +
            evaluar(funcion, x - h)) / h**2


# =====================================================================
# MÉTODOS PARA ECUACIONES NO LINEALES
# Cada método devuelve: (filas, raiz, convergio, mensaje_extra)
# =====================================================================

def metodo_punto_fijo(f, g, x, tol, limite):
    filas = []
    convergio = False
    for i in range(1, limite + 1):
        fx = evaluar(f, x)
        nuevo = evaluar(g, x)
        error = abs(nuevo - x)
        filas.append((i, x, fx, nuevo, error))
        if error < tol:
            x = nuevo
            convergio = True
            break
        x = nuevo
    return filas, x, convergio, ""


def metodo_newton(f, x, tol, limite):
    filas = []
    convergio = False
    for i in range(1, limite + 1):
        fx = evaluar(f, x)
        d1 = derivada(f, x)
        if abs(d1) < 1e-12:
            raise ValueError("La derivada es demasiado cercana a cero.")
        nuevo = x - fx / d1
        error = abs(nuevo - x)
        filas.append((i, x, fx, nuevo, error))
        if error < tol:
            x = nuevo
            convergio = True
            break
        x = nuevo
    return filas, x, convergio, ""


def metodo_newton2(f, x, tol, limite):
    filas = []
    convergio = False
    for i in range(1, limite + 1):
        fx = evaluar(f, x)
        d1 = derivada(f, x)
        d2 = derivada2(f, x)
        denominador = d1 ** 2 - fx * d2
        if abs(denominador) < 1e-12:
            raise ValueError("El denominador es demasiado cercano a cero.")
        nuevo = x - (fx * d1) / denominador
        error = abs(nuevo - x)
        filas.append((i, x, fx, nuevo, error))
        if error < tol:
            x = nuevo
            convergio = True
            break
        x = nuevo
    return filas, x, convergio, ""


def metodo_secante(f, x0, x1, tol, limite):
    """x_{n+1} = x_n - (x_n - x_{n-1}) * f(x_n) / (f(x_n) - f(x_{n-1}))"""
    filas = []
    convergio = False
    x2 = x1
    for i in range(1, limite + 1):
        f0 = evaluar(f, x0)
        f1 = evaluar(f, x1)
        if abs(f1 - f0) < 1e-14:
            raise ValueError(
                "f(xₙ) y f(xₙ₋₁) son iguales: división entre cero.")
        x2 = x1 - (x1 - x0) * f1 / (f1 - f0)
        error = abs(x2 - x1)
        filas.append((i, x0, x1, f1, x2, error))
        if error < tol:
            convergio = True
            break
        x0, x1 = x1, x2
    return filas, x2, convergio, ""


def metodo_regula_falsi(f, xi, xd, tol, limite):
    """xM = xI - (xI - xD) * f(xI) / (f(xI) - f(xD))"""
    fi = evaluar(f, xi)
    fd = evaluar(f, xd)
    if fi * fd > 0:
        raise ValueError(
            "f(xI) y f(xD) tienen el mismo signo.\n"
            "No hay garantía de raíz en el intervalo.")
    filas = []
    convergio = False
    xm = xi
    for i in range(1, limite + 1):
        if abs(fi - fd) < 1e-14:
            raise ValueError("f(xI) y f(xD) son iguales: división entre cero.")
        xm = xi - (xi - xd) * fi / (fi - fd)
        fm = evaluar(f, xm)
        filas.append((i, xi, xd, xm, fm, abs(fm)))
        if abs(fm) < tol:
            convergio = True
            break
        # Se reemplaza el extremo que tenga el mismo signo que f(xM)
        if fm * fi > 0:
            xi, fi = xm, fm
        else:
            xd, fd = xm, fm
    return filas, xm, convergio, ""


def metodo_biseccion(f, xi, xd, tol, limite):
    """xM = (xI + xD) / 2"""
    fi = evaluar(f, xi)
    fd = evaluar(f, xd)
    if fi * fd > 0:
        raise ValueError(
            "f(xI) y f(xD) tienen el mismo signo.\n"
            "No hay garantía de raíz en el intervalo.")
    a0 = xd - xi
    n_teorico = math.ceil((math.log(a0) - math.log(tol)) / math.log(2))
    filas = []
    convergio = False
    xm = xi
    for i in range(1, limite + 1):
        xm = (xi + xd) / 2
        fm = evaluar(f, xm)
        error = (xd - xi) / 2
        filas.append((i, xi, xd, xm, fm, error))
        if fm == 0 or error < tol:
            convergio = True
            break
        if fi * fm < 0:
            xd, fd = xm, fm
        else:
            xi, fi = xm, fm
    msg = f"Iteraciones necesarias (teórico): n = {n_teorico}"
    return filas, xm, convergio, msg



# =====================================================================
# GRÁFICOS DE ECUACIONES NO LINEALES
# =====================================================================


def mostrar_grafico_ecuacion(parent, funcion, metodo, datos):  # devuelve Figure
    """Abre una ventana independiente con la función y las iteraciones."""
    from matplotlib.figure import Figure

    xs_iter = datos.get("iteraciones", [])
    referencias = [v for v in xs_iter if isinstance(v, (int, float))
                   and math.isfinite(v)]
    referencias += [datos.get("raiz", 0)]
    if datos.get("a") is not None:
        referencias.append(datos["a"])
    if datos.get("b") is not None:
        referencias.append(datos["b"])

    centro_min = min(referencias) if referencias else -5
    centro_max = max(referencias) if referencias else 5
    amplitud = centro_max - centro_min
    margen = max(amplitud * 0.35, 2.0)
    xmin, xmax = centro_min - margen, centro_max + margen
    if xmin == xmax:
        xmin, xmax = xmin - 5, xmax + 5

    # Muestreo de la función sin detener el gráfico por dominios inválidos.
    puntos_x, puntos_y = [], []
    cantidad = 700
    paso = (xmax - xmin) / (cantidad - 1)
    for i in range(cantidad):
        xx = xmin + i * paso
        try:
            yy = evaluar(funcion, xx)
            if math.isfinite(yy) and abs(yy) < 1e8:
                puntos_x.append(xx)
                puntos_y.append(yy)
            else:
                puntos_x.append(xx)
                puntos_y.append(float("nan"))
        except Exception:
            puntos_x.append(xx)
            puntos_y.append(float("nan"))


    figura = Figure(figsize=(8.5, 5.5), dpi=100)
    ax = figura.add_subplot(111)
    ax.plot(puntos_x, puntos_y, label=f"f(x) = {funcion}", color="#1769aa",
            linewidth=2)
    ax.axhline(0, color="black", linewidth=0.9)
    ax.axvline(0, color="black", linewidth=0.7, alpha=0.6)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax.set_xlabel("x")
    ax.set_ylabel("f(x)")
    ax.set_title("Método de " + metodo)
    ax.legend(loc="best")

    # Puntos de aproximación y elementos geométricos de cada método.
    if metodo == "Punto Fijo":
        g = datos.get("g")
        if g:
            gx, gy = [], []
            for i in range(cantidad):
                xx = xmin + i * paso
                try:
                    yy = evaluar(g, xx)
                    gx.append(xx)
                    gy.append(yy if math.isfinite(yy) and abs(yy) < 1e8
                              else float("nan"))
                except Exception:
                    gx.append(xx)
                    gy.append(float("nan"))
            ax.plot(gx, gy, label=f"g(x) = {g}", color="#e07a1f",
                    linewidth=1.8)
            ax.plot([xmin, xmax], [xmin, xmax], "--", color="#555555",
                    label="y = x")
            # Diagrama de telaraña (cobweb) de las iteraciones.
            if xs_iter:
                x_actual = datos.get("a")
                for x_siguiente in xs_iter:
                    try:
                        y_actual = evaluar(g, x_actual)
                        ax.plot([x_actual, x_actual], [x_actual, y_actual],
                                color="#2e8b57", alpha=0.65, linewidth=1)
                        ax.plot([x_actual, x_siguiente],
                                [y_actual, y_actual], color="#2e8b57",
                                alpha=0.65, linewidth=1)
                        x_actual = x_siguiente
                    except Exception:
                        break

    elif metodo in ("Newton-Raphson", "Newton de Segundo Orden"):
        for xk in xs_iter:
            try:
                fk = evaluar(funcion, xk)
                d1 = derivada(funcion, xk)
                if metodo == "Newton-Raphson":
                    pendiente = d1
                    intercepto = fk - pendiente * xk
                    etiqueta = "Tangente"
                    ax.plot([xmin, xmax],
                            [pendiente*xmin + intercepto,
                             pendiente*xmax + intercepto],
                            color="#e07a1f", alpha=0.22, linewidth=1)
                else:
                    d2 = derivada2(funcion, xk)
                    xx = [xmin + j * paso for j in range(cantidad)]
                    yy = [fk + d1*(u-xk) + 0.5*d2*(u-xk)**2 for u in xx]
                    ax.plot(xx, yy, color="#e07a1f", alpha=0.20,
                            linewidth=1)
            except Exception:
                pass

    elif metodo in ("Secante", "Regula Falsi (Posición Falsa)",
                    "Bisección"):
        if metodo == "Secante":
            pares = datos.get("pares", [])
        else:
            pares = datos.get("intervalos", [])
        for izquierda, derecha in pares:
            try:
                fi, fd = evaluar(funcion, izquierda), evaluar(funcion, derecha)
                ax.plot([izquierda, derecha], [fi, fd], color="#e07a1f",
                        alpha=0.30, linewidth=1.2)
            except Exception:
                pass

    if xs_iter:
        ys_iter = []
        for xx in xs_iter:
            try:
                ys_iter.append(evaluar(funcion, xx))
            except Exception:
                ys_iter.append(float("nan"))
        ax.scatter(xs_iter, ys_iter, color="#d62728", s=28,
                   zorder=5, label="Aproximaciones")
    raiz = datos.get("raiz")
    if raiz is not None:
        try:
            ax.scatter([raiz], [evaluar(funcion, raiz)], color="#198754",
                       marker="*", s=150, zorder=6, label=f"Raíz ≈ {raiz:.6g}")
        except Exception:
            pass
    ax.legend(loc="best")
    figura.tight_layout()

    return figura


# =====================================================================
# MÉTODOS PARA SISTEMAS DE ECUACIONES LINEALES
# =====================================================================

def parsear_matriz(texto):
    """Lee la matriz aumentada [A | b] escrita por filas."""
    filas = []
    for linea in texto.strip().splitlines():
        linea = linea.replace(";", " ").replace("|", " ").replace("\t", " ")
        partes = linea.split()
        if partes:
            try:
                filas.append([float(p) for p in partes])
            except ValueError:
                raise ValueError(
                    "La matriz solo debe contener números.\n"
                    "Use punto como separador decimal.")
    if not filas:
        raise ValueError("Ingrese la matriz aumentada [A | b].")
    n = len(filas)
    for fila in filas:
        if len(fila) != n + 1:
            raise ValueError(
                f"La matriz aumentada debe ser de {n} filas × {n + 1} "
                f"columnas (coeficientes + término independiente).")
    return filas


def formato_matriz(M):
    n = len(M)
    texto = ""
    for fila in M:
        celdas = "".join(f"{v:11.4f}" for v in fila[:n])
        texto += celdas + "  |" + f"{fila[n]:11.4f}\n"
    return texto


def resolver_sustitucion(M):
    n = len(M)
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        suma = sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = (M[i][n] - suma) / M[i][i]
    return x


def gauss_pivoteo(M):
    """Gauss con pivoteo parcial. Devuelve (texto_pasos, x, determinante)."""
    A = [fila[:] for fila in M]
    n = len(A)
    signo = 1
    pasos = "MATRIZ INICIAL\n" + formato_matriz(A) + "\n"

    for k in range(n):
        # Pivote: mayor valor absoluto de la columna
        p = max(range(k, n), key=lambda i: abs(A[i][k]))
        if abs(A[p][k]) < 1e-12:
            raise ValueError(
                "El sistema es singular (pivote cero): no tiene solución única.")
        if p != k:
            A[k], A[p] = A[p], A[k]
            signo *= -1
            pasos += (f"--- Columna {k + 1}: pivote {A[k][k]:.4f}. "
                      f"Se intercambia L{k + 1} <-> L{p + 1}\n")
            pasos += formato_matriz(A) + "\n"
        else:
            pasos += f"--- Columna {k + 1}: pivote {A[k][k]:.4f} (sin intercambio)\n"

        # Eliminación hacia abajo
        for i in range(k + 1, n):
            factor = A[i][k] / A[k][k]
            if factor != 0:
                pasos += (f"L{i + 1} = L{i + 1} - ({factor:.4f})*L{k + 1}\n")
                A[i] = [A[i][j] - factor * A[k][j] for j in range(n + 1)]
                A[i][k] = 0.0
        pasos += formato_matriz(A) + "\n"

    det = signo
    for k in range(n):
        det *= A[k][k]

    x = resolver_sustitucion(A)
    return pasos, x, det


def jordan_pivoteo(M):
    """Gauss-Jordan con pivoteo parcial. Devuelve (texto_pasos, x, det)."""
    A = [fila[:] for fila in M]
    n = len(A)
    signo = 1
    pasos = "MATRIZ INICIAL\n" + formato_matriz(A) + "\n"

    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(A[i][k]))
        if abs(A[p][k]) < 1e-12:
            raise ValueError(
                "El sistema es singular (pivote cero): no tiene solución única.")
        if p != k:
            A[k], A[p] = A[p], A[k]
            signo *= -1
            pasos += (f"--- Columna {k + 1}: pivote {A[k][k]:.4f}. "
                      f"Se intercambia L{k + 1} <-> L{p + 1}\n")
        else:
            pasos += f"--- Columna {k + 1}: pivote {A[k][k]:.4f} (sin intercambio)\n"

        # Eliminación arriba y abajo del pivote
        for i in range(n):
            if i != k:
                factor = A[i][k] / A[k][k]
                if factor != 0:
                    pasos += (f"L{i + 1} = L{i + 1} - ({factor:.4f})*L{k + 1}\n")
                    A[i] = [A[i][j] - factor * A[k][j] for j in range(n + 1)]
                    A[i][k] = 0.0
        pasos += formato_matriz(A) + "\n"

    det = signo
    for k in range(n):
        det *= A[k][k]

    x = [A[i][n] / A[i][i] for i in range(n)]
    pasos += "Sistema diagonal: xᵢ = bᵢ / aᵢᵢ\n"
    return pasos, x, det


def verificar_iterativo(M):
    """Comprueba diagonal no nula y avisa si no es diagonal dominante."""
    n = len(M)
    for i in range(n):
        if abs(M[i][i]) < 1e-12:
            raise ValueError(
                f"El elemento a{i + 1}{i + 1} de la diagonal es 0.\n"
                "Reordene las ecuaciones para que la diagonal sea no nula.")
    dominante = all(
        abs(M[i][i]) >= sum(abs(M[i][j]) for j in range(n) if j != i)
        for i in range(n))
    return dominante


def jacobi(M, x0, tol, limite):
    """Devuelve (encabezado, filas, x, convergio)."""
    n = len(M)
    x = x0[:]
    filas = [[0] + x[:] + [None]]
    convergio = False
    for k in range(1, limite + 1):
        nuevo = []
        for i in range(n):
            suma = sum(M[i][j] * x[j] for j in range(n) if j != i)
            nuevo.append((M[i][n] - suma) / M[i][i])
        d = math.sqrt(sum((nuevo[i] - x[i]) ** 2 for i in range(n)))
        filas.append([k] + nuevo[:] + [d])
        x = nuevo
        if d > 1e100 or math.isnan(d):
            raise ValueError("El método diverge (los valores crecen sin límite).")
        if d < tol:
            convergio = True
            break
    encabezado = ["k"] + [f"x{i + 1}" for i in range(n)] + ["||d||"]
    return encabezado, filas, x, convergio


def gauss_seidel(M, x0, tol, limite):
    """Devuelve (encabezado, filas, x, convergio).
    Error por incógnita: Eᵢ = |bᵢ - fᵢ(x)| (residuo de cada ecuación)."""
    n = len(M)
    x = x0[:]
    filas = [[0] + x[:] + [None] * n]
    convergio = False
    for k in range(1, limite + 1):
        for i in range(n):
            suma = sum(M[i][j] * x[j] for j in range(n) if j != i)
            x[i] = (M[i][n] - suma) / M[i][i]   # usa valores ya actualizados
        errores = [abs(M[i][n] - sum(M[i][j] * x[j] for j in range(n)))
                   for i in range(n)]
        filas.append([k] + x[:] + errores)
        if max(errores) > 1e100 or any(math.isnan(e) for e in errores):
            raise ValueError("El método diverge (los valores crecen sin límite).")
        if max(errores) < tol:
            convergio = True
            break
    encabezado = (["k"] + [f"x{i + 1}" for i in range(n)]
                  + [f"E{i + 1}" for i in range(n)])
    return encabezado, filas, x, convergio


def tabla_texto(encabezado, filas, decimales=5):
    """Convierte las iteraciones en una tabla de texto alineada."""
    ancho = 12
    texto = "".join(f"{h:>{ancho}}" for h in encabezado) + "\n"
    texto += "-" * (ancho * len(encabezado)) + "\n"
    for fila in filas:
        linea = ""
        for j, v in enumerate(fila):
            if v is None:
                linea += f"{'---':>{ancho}}"
            elif j == 0:
                linea += f"{v:>{ancho}d}"
            else:
                linea += f"{v:>{ancho}.{decimales}f}"
        texto += linea + "\n"
    return texto


# =====================================================================
# UTILIDADES DE FORMATO
# =====================================================================

def tabla_generica(encabezados, filas, ancho=12, dec=5):
    """Tabla de texto alineada. Acepta None (vacío), str, int y float."""
    texto = "".join(f"{h:>{ancho}}" for h in encabezados) + "\n"
    texto += "-" * (ancho * len(encabezados)) + "\n"
    for fila in filas:
        for v in fila:
            if v is None:
                celda = ""
            elif isinstance(v, str):
                celda = v
            elif isinstance(v, int):
                celda = str(v)
            else:
                celda = f"{v:.{dec}f}"
            texto += f"{celda:>{ancho}}"
        texto += "\n"
    return texto


def texto_polinomio(coef, var="x"):
    """Coeficientes en orden ascendente -> 'c0 + c1·x - c2·x^2 ...'"""
    partes = ""
    for k, c in enumerate(coef):
        if abs(c) < 1e-12:
            continue
        mag = f"{abs(c):.6g}"
        if k == 0:
            term = mag
        elif k == 1:
            term = f"{mag}·{var}"
        else:
            term = f"{mag}·{var}^{k}"
        if not partes:
            partes = ("-" if c < 0 else "") + term
        else:
            partes += (" − " if c < 0 else " + ") + term
    return partes or "0"


def parsear_lista(texto, nombre="valores"):
    """Lee números separados por espacios (o ';'). Admite coma decimal."""
    tokens = texto.replace(";", " ").replace(",", ".").split()
    if not tokens:
        raise ValueError(f"Ingrese los {nombre}.")
    try:
        return [float(t) for t in tokens]
    except ValueError:
        raise ValueError(f"Los {nombre} deben ser números "
                         f"separados por espacios.")


def parsear_datos(texto):
    """Lee pares 'x y' (uno por línea). Devuelve xs, ys ordenados por x."""
    pares = []
    for linea in texto.strip().splitlines():
        partes = (linea.replace(";", " ").replace("\t", " ")
                  .replace(",", ".").split())
        if not partes:
            continue
        if len(partes) != 2:
            raise ValueError(
                "Cada línea debe tener exactamente 2 números: x y\n"
                f"Línea inválida: «{linea.strip()}»")
        try:
            pares.append((float(partes[0]), float(partes[1])))
        except ValueError:
            raise ValueError("Los datos deben ser números "
                             "(use punto como separador decimal).")
    if len(pares) < 2:
        raise ValueError("Ingrese al menos 2 puntos (x y).")
    pares.sort(key=lambda p: p[0])
    xs = [p[0] for p in pares]
    ys = [p[1] for p in pares]
    if len(set(xs)) != len(xs):
        raise ValueError("Hay valores de x repetidos.")
    return xs, ys


# =====================================================================
# ERRORES
# =====================================================================

E_ABS = "Error absoluto"
E_REL = "Error relativo"
E_POR = "Error porcentual"
E_RED = "Error de redondeo"
E_TRU = "Error de truncamiento"
E_TOD = "Todos los errores"
E_PRO = "Propagación de errores (funciones)"
E_TAY = "Desarrollo de Taylor"


def redondear(v, dec):
    f = 10 ** dec
    return math.copysign(math.floor(round(abs(v) * f, 9) + 0.5) / f, v)


def truncar(v, dec):
    f = 10 ** dec
    return math.copysign(math.floor(round(abs(v) * f, 9)) / f, v)


def _bloque_abs(vv, va, completo):
    ea = abs(vv - va)
    s = f"Error absoluto    Ea = |Vv − Va| = |{vv:.5f} − {va:.5f}| = {ea:.5f}\n"
    if completo:
        if vv == 0:
            raise ValueError("El valor verdadero no puede ser 0 para el "
                             "error relativo / porcentual.")
        er = ea / abs(vv)
        s += (f"Error relativo    Er = Ea / |Vv| = {ea:.5f} / {abs(vv):.5f}"
              f" = {er:.5f}\n")
        s += f"Error porcentual  Ep = Er × 100 = {er * 100:.5f} %\n"
    return s


def texto_errores(tema, real, aprox, dec):
    s = ""
    if tema == E_ABS:
        s += _bloque_abs(real, aprox, False)
    elif tema == E_REL:
        if real == 0:
            raise ValueError("El valor verdadero no puede ser 0.")
        ea = abs(real - aprox)
        er = ea / abs(real)
        s += f"Error absoluto    Ea = |Vv − Va| = {ea:.5f}\n"
        s += (f"Error relativo    Er = Ea / |Vv| = {ea:.5f} / {abs(real):.5f}"
              f" = {er:.5f}\n")
    elif tema == E_POR:
        s += _bloque_abs(real, aprox, True)
    elif tema in (E_RED, E_TRU, E_TOD):
        if tema == E_TOD:
            s += _bloque_abs(real, aprox, True) + "\n"
        if dec < 0:
            raise ValueError("Los decimales no pueden ser negativos.")
        if tema in (E_RED, E_TOD):
            vr = redondear(real, dec)
            e = abs(real - vr)
            s += (f"REDONDEO a {dec} decimales\n"
                  f"Valor verdadero = {real:.5f}\n"
                  f"Valor redondeado = {vr:.{max(dec, 5)}f}\n"
                  f"Error de redondeo = |Vv − Vred| = {e:.5f}\n")
            if real != 0:
                s += (f"Error relativo = {e / abs(real):.5f}   "
                      f"Porcentual = {e / abs(real) * 100:.5f} %\n")
            s += "\n"
        if tema in (E_TRU, E_TOD):
            vt = truncar(real, dec)
            e = abs(real - vt)
            s += (f"TRUNCAMIENTO a {dec} decimales\n"
                  f"Valor verdadero = {real:.5f}\n"
                  f"Valor truncado = {vt:.{max(dec, 5)}f}\n"
                  f"Error de truncamiento = |Vv − Vtrunc| = {e:.5f}\n")
            if real != 0:
                s += (f"Error relativo = {e / abs(real):.5f}   "
                      f"Porcentual = {e / abs(real) * 100:.5f} %\n")
    return s


def texto_propagacion(funcion, valores, deltas):
    """Δf ≈ Σ |∂f/∂xᵢ| · Δxᵢ  (variables x, y, z, w)."""
    n = len(valores)
    if n < 1 or n > 4:
        raise ValueError("Se admiten de 1 a 4 variables (x, y, z, w).")
    if len(deltas) != n:
        raise ValueError("Debe ingresar un error Δ por cada valor.")
    nombres = list("xyzw")[:n]
    asign = dict(zip(nombres, valores))
    f0 = evaluar_vars(funcion, asign)

    filas = []
    delta_f = 0.0
    for i, nom in enumerate(nombres):
        h = 1e-6 * max(1.0, abs(valores[i]))
        a1 = dict(asign)
        a2 = dict(asign)
        a1[nom] = valores[i] + h
        a2[nom] = valores[i] - h
        d = (evaluar_vars(funcion, a1) - evaluar_vars(funcion, a2)) / (2 * h)
        aporte = abs(d) * abs(deltas[i])
        delta_f += aporte
        filas.append((nom, valores[i], deltas[i], d, aporte))

    s = "PROPAGACIÓN DE ERRORES:   Δf ≈ Σ |∂f/∂xᵢ| · Δxᵢ\n\n"
    s += f"f({', '.join(nombres)}) = {f0:.6f}\n\n"
    s += tabla_generica(["variable", "valor", "Δ (error)", "∂f/∂xᵢ",
                         "|∂f/∂xᵢ|·Δ"], filas, ancho=14, dec=6)
    s += f"\nError absoluto de f:    Δf = {delta_f:.6f}\n"
    if f0 != 0:
        er = delta_f / abs(f0)
        s += f"Error relativo:         Δf / |f| = {er:.6f}\n"
        s += f"Error porcentual:       {er * 100:.4f} %\n"
    s += (f"\nResultado:  f = {f0:.6f} ± {delta_f:.6f}\n"
          f"Intervalo:  [{f0 - delta_f:.6f} ,  {f0 + delta_f:.6f}]\n")
    return s


# =====================================================================
# DESARROLLO DE TAYLOR  (series de potencias truncadas: derivadas exactas)
# =====================================================================

class Serie:
    """Serie de Taylor truncada c0 + c1 t + ... + cN t^N."""

    def __init__(self, coef):
        self.c = list(coef)
        self.N = len(self.c) - 1

    @staticmethod
    def const(v, N):
        return Serie([float(v)] + [0.0] * N)

    def _l(self, o):
        return o if isinstance(o, Serie) else Serie.const(o, self.N)

    def __add__(self, o):
        o = self._l(o)
        return Serie([a + b for a, b in zip(self.c, o.c)])

    __radd__ = __add__

    def __sub__(self, o):
        o = self._l(o)
        return Serie([a - b for a, b in zip(self.c, o.c)])

    def __rsub__(self, o):
        return self._l(o) - self

    def __neg__(self):
        return Serie([-a for a in self.c])

    def __pos__(self):
        return self

    def __mul__(self, o):
        o = self._l(o)
        return Serie([sum(self.c[i] * o.c[k - i] for i in range(k + 1))
                      for k in range(self.N + 1)])

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = self._l(o)
        b0 = o.c[0]
        if b0 == 0:
            raise ZeroDivisionError
        q = []
        for k in range(self.N + 1):
            s = self.c[k] - sum(o.c[j] * q[k - j] for j in range(1, k + 1))
            q.append(s / b0)
        return Serie(q)

    def __rtruediv__(self, o):
        return self._l(o) / self

    def __pow__(self, r):
        if isinstance(r, Serie):
            return s_exp(r * s_log(self))
        if float(r).is_integer():
            r = int(r)
            if r >= 0:
                res = Serie.const(1, self.N)
                for _ in range(r):
                    res = res * self
                return res
            return Serie.const(1, self.N) / (self ** (-r))
        a0 = self.c[0]
        if a0 <= 0:
            raise ValueError("Potencia no derivable en el centro a "
                             "(la base debe ser positiva).")
        p = [a0 ** r]
        for k in range(1, self.N + 1):
            s = sum(((r + 1) * j - k) * self.c[j] * p[k - j]
                    for j in range(1, k + 1))
            p.append(s / (k * a0))
        return Serie(p)

    def __rpow__(self, base):
        if base <= 0:
            raise ValueError("La base de la potencia debe ser positiva.")
        return s_exp(self * math.log(base))


def s_exp(u):
    if not isinstance(u, Serie):
        return math.exp(u)
    e = [math.exp(u.c[0])]
    for k in range(1, u.N + 1):
        e.append(sum(j * u.c[j] * e[k - j] for j in range(1, k + 1)) / k)
    return Serie(e)


def s_log(u):
    if not isinstance(u, Serie):
        return math.log(u)
    a0 = u.c[0]
    if a0 <= 0:
        raise ValueError("El logaritmo no está definido en el centro a.")
    lg = [math.log(a0)]
    for k in range(1, u.N + 1):
        s = u.c[k] - sum(j * lg[j] * u.c[k - j] for j in range(1, k)) / k
        lg.append(s / a0)
    return Serie(lg)


def _sincos(u):
    s = [math.sin(u.c[0])]
    c = [math.cos(u.c[0])]
    for k in range(1, u.N + 1):
        s.append(sum(j * u.c[j] * c[k - j] for j in range(1, k + 1)) / k)
        c.append(-sum(j * u.c[j] * s[k - j] for j in range(1, k + 1)) / k)
    return Serie(s), Serie(c)


def s_sin(u):
    return _sincos(u)[0] if isinstance(u, Serie) else math.sin(u)


def s_cos(u):
    return _sincos(u)[1] if isinstance(u, Serie) else math.cos(u)


def s_tan(u):
    if not isinstance(u, Serie):
        return math.tan(u)
    s, c = _sincos(u)
    return s / c


def s_sqrt(u):
    return u ** 0.5 if isinstance(u, Serie) else math.sqrt(u)


def s_log10(u):
    if isinstance(u, Serie):
        return s_log(u) / math.log(10)
    return math.log10(u)


def s_abs(u):
    if isinstance(u, Serie):
        return u if u.c[0] >= 0 else -u
    return abs(u)


def coeficientes_taylor(funcion, a, n):
    """Devuelve [c0..cn] con ck = f^(k)(a)/k!"""
    x = Serie([a, 1.0] + [0.0] * (n - 1))
    ns = {"sin": s_sin, "cos": s_cos, "tan": s_tan, "exp": s_exp,
          "log": s_log, "ln": s_log, "log10": s_log10, "sqrt": s_sqrt,
          "abs": s_abs, "pi": math.pi, "e": math.e, "x": x}
    try:
        res = eval(preparar_funcion(funcion), {"__builtins__": {}}, ns)
    except ZeroDivisionError:
        raise ValueError("División entre cero en el centro a.")
    except ValueError as err:
        msg = str(err)
        if "domain" in msg:
            msg = "La función no está definida en el centro a."
        raise ValueError(msg)
    except Exception:
        raise ValueError("La función ingresada no es válida.")
    if not isinstance(res, Serie):
        res = Serie.const(res, n)
    return res.c


def texto_taylor(funcion, a, xv, n):
    if n < 1 or n > 30:
        raise ValueError("El orden n debe estar entre 1 y 30.")
    coef = coeficientes_taylor(funcion, a, n)
    real = evaluar(funcion, xv)
    dx = xv - a
    var = "x" if a == 0 else f"(x{'−' if a > 0 else '+'}{abs(a):g})"

    s = f"DESARROLLO DE TAYLOR  de  f(x) = {funcion}\n"
    s += f"alrededor de a = {a:g}   (orden n = {n})\n"
    if a == 0:
        s += "(con a = 0 es el desarrollo de Maclaurin)\n"
    s += "\nP(x) = Σ  f⁽ᵏ⁾(a)/k! · (x − a)ᵏ\n\n"
    s += "P(x) = " + texto_polinomio(coef, var) + "\n\n"

    filas = []
    acum = 0.0
    for k in range(n + 1):
        termino = coef[k] * dx ** k
        acum += termino
        filas.append((k, coef[k] * math.factorial(k), coef[k], termino,
                      acum, abs(real - acum)))
    s += f"Evaluación en x = {xv:g}   (x − a = {dx:g})\n\n"
    s += tabla_generica(["k", "f⁽ᵏ⁾(a)", "f⁽ᵏ⁾(a)/k!", "término",
                         "P_k(x)", "|f − P_k|"], filas, ancho=13, dec=6)
    ea = abs(real - acum)
    s += f"\nValor aproximado  P_{n}({xv:g}) = {acum:.8f}\n"
    s += f"Valor exacto      f({xv:g})    = {real:.8f}\n"
    s += f"Error absoluto    = {ea:.8f}\n"
    if real != 0:
        s += (f"Error relativo    = {ea / abs(real):.8f}\n"
              f"Error porcentual  = {ea / abs(real) * 100:.6f} %\n")
    return s


# =====================================================================
# INTERPOLACIÓN
# =====================================================================

I_LIN = "Interpolación lineal"
I_ADE = "Newton hacia adelante"
I_ATR = "Newton hacia atrás"
I_LAG = "Polinomio de Lagrange"
I_DD = "Diferencias divididas"


def paso_constante(xs):
    h = xs[1] - xs[0]
    for i in range(len(xs) - 1):
        if abs((xs[i + 1] - xs[i]) - h) > 1e-6 * abs(h) + 1e-12:
            return None
    return h


def tabla_diferencias(ys):
    dif = [ys[:]]
    for k in range(1, len(ys)):
        dif.append([dif[k - 1][i + 1] - dif[k - 1][i]
                    for i in range(len(ys) - k)])
    return dif


def newton_adelante(xs, ys, xp, orden):
    n = len(xs)
    h = xs[1] - xs[0]
    dif = tabla_diferencias(ys)
    P = (xp - xs[0]) / h
    res = ys[0]
    coef = 1.0
    out = [(0, res)]
    for k in range(1, orden + 1):
        coef *= (P - (k - 1)) / k
        res += dif[k][0] * coef
        out.append((k, res))
    return P, out


def newton_atras(xs, ys, xp, orden):
    n = len(xs)
    h = xs[1] - xs[0]
    dif = tabla_diferencias(ys)
    P = (xp - xs[-1]) / h
    res = ys[-1]
    coef = 1.0
    out = [(0, res)]
    for k in range(1, orden + 1):
        coef *= (P + (k - 1)) / k
        res += dif[k][n - 1 - k] * coef
        out.append((k, res))
    return P, out


def lagrange_valor(xs, ys, xp):
    n = len(xs)
    L = []
    for i in range(n):
        li = 1.0
        for j in range(n):
            if j != i:
                li *= (xp - xs[j]) / (xs[i] - xs[j])
        L.append(li)
    return L, sum(ys[i] * L[i] for i in range(n))


def lagrange_polinomio(xs, ys):
    """Coeficientes ascendentes del polinomio de Lagrange expandido."""
    n = len(xs)
    total = [0.0] * n
    for i in range(n):
        poly = [1.0]
        denom = 1.0
        for j in range(n):
            if j != i:
                nuevo = [0.0] * (len(poly) + 1)
                for k, c in enumerate(poly):
                    nuevo[k] += c * (-xs[j])
                    nuevo[k + 1] += c
                poly = nuevo
                denom *= (xs[i] - xs[j])
        for k in range(n):
            total[k] += ys[i] / denom * poly[k]
    return total


def diferencias_divididas(xs, ys):
    n = len(xs)
    t = [ys[:]]
    for k in range(1, n):
        t.append([(t[k - 1][i + 1] - t[k - 1][i]) / (xs[i + k] - xs[i])
                  for i in range(n - k)])
    return t


def newton_dd(xs, t, xp, orden):
    res = t[0][0]
    prod = 1.0
    out = [(0, res)]
    for k in range(1, orden + 1):
        prod *= (xp - xs[k - 1])
        res += t[k][0] * prod
        out.append((k, res))
    return out


def _tabla_dif_texto(xs, ys, dif, atras):
    n = len(xs)
    simbolo = "∇" if atras else "Δ"
    enc = ["i", "x", "f(x)"] + [f"{simbolo}^{k}f" for k in range(1, n)]
    filas = []
    for i in range(n):
        fila = [i, xs[i], ys[i]]
        for k in range(1, n):
            if atras:
                fila.append(dif[k][i - k] if i >= k else None)
            else:
                fila.append(dif[k][i] if i <= n - 1 - k else None)
        filas.append(fila)
    return tabla_generica(enc, filas, ancho=12, dec=5)


def _resumen_ordenes(out, xp):
    s = ""
    for k, val in out:
        s += f"   Orden {k}:  f({xp:g}) = {val:.6f}\n"
    if len(out) >= 2:
        k = out[-1][0]
        e = abs(out[-1][1] - out[-2][1])
        s += (f"   Error entre el orden {k - 1} y el orden {k}:  "
              f"|{out[-1][1]:.6f} − {out[-2][1]:.6f}| = {e:.6f}\n")
    return s


def texto_interpolacion(metodo, xs, ys, xps, orden):
    n = len(xs)
    s = f"{metodo.upper()}\n\n"
    fuera = [xp for xp in xps if xp < xs[0] or xp > xs[-1]]

    if metodo == I_LIN:
        for xp in xps:
            if xp <= xs[0]:
                i = 0
            elif xp >= xs[-1]:
                i = n - 2
            else:
                i = max(j for j in range(n - 1) if xs[j] <= xp)
            x0, x1, y0, y1 = xs[i], xs[i + 1], ys[i], ys[i + 1]
            val = y0 + (y1 - y0) / (x1 - x0) * (xp - x0)
            s += f"xp = {xp:g}\n"
            s += f"   Puntos usados: ({x0:g}, {y0:g})  y  ({x1:g}, {y1:g})\n"
            s += "   f(xp) = y0 + (y1 − y0)/(x1 − x0) · (xp − x0)\n"
            s += (f"   f({xp:g}) = {y0:g} + ({y1:g} − {y0:g})/({x1:g} − {x0:g})"
                  f" · ({xp:g} − {x0:g}) = {val:.6f}\n\n")

    elif metodo in (I_ADE, I_ATR):
        h = paso_constante(xs)
        if h is None:
            raise ValueError("Para Newton, los valores de x deben estar "
                             "equiespaciados (h constante).")
        atras = metodo == I_ATR
        dif = tabla_diferencias(ys)
        maxk = min(orden, n - 1)
        s += f"h = {h:g}\n"
        s += ("x₀ = último valor tabulado = "
              f"{xs[-1]:g}\n" if atras else
              f"x₀ = primer valor tabulado = {xs[0]:g}\n")
        s += "\nTABLA DE DIFERENCIAS\n" + _tabla_dif_texto(xs, ys, dif, atras)
        if orden > n - 1:
            s += (f"\n(Con {n} puntos el orden máximo es {n - 1}; "
                  f"se usa orden {maxk}.)\n")
        s += "\n"
        for xp in xps:
            if atras:
                P, out = newton_atras(xs, ys, xp, maxk)
            else:
                P, out = newton_adelante(xs, ys, xp, maxk)
            x0 = xs[-1] if atras else xs[0]
            s += f"xp = {xp:g}     P = (xp − x₀)/h = ({xp:g} − {x0:g})/{h:g}"
            s += f" = {P:.6f}\n" + _resumen_ordenes(out, xp) + "\n"

    elif metodo == I_LAG:
        coef = lagrange_polinomio(xs, ys)
        s += f"Grado del polinomio: {n - 1}\n"
        s += "FORMULA DE LAGRANGE\n"
        s += "P(x) = Σ f(xᵢ) · Π[(x − xⱼ)/(xᵢ − xⱼ)], con j ≠ i\n\n"
        s += "P(x) = "
        terminos = []
        for i in range(n):
            factores = [f"(x − {xs[j]:g})/({xs[i]:g} − {xs[j]:g})"
                        for j in range(n) if j != i]
            terminos.append(f"({ys[i]:g})·" + "·".join(factores))
        s += "\n       + ".join(terminos) + "\n\n"
        s += "Polinomio desarrollado: P(x) = " + texto_polinomio(coef) + "\n\n"
        for xp in xps:
            L, val = lagrange_valor(xs, ys, xp)
            s += f"EVALUACION EN xp = {xp:g}\n"
            filas = [(i, xs[i], ys[i], L[i], ys[i] * L[i]) for i in range(n)]
            s += tabla_generica(["i", "xᵢ", "f(xᵢ)", "Lᵢ(xp)", "f(xᵢ)·Lᵢ"],
                                filas, ancho=13, dec=6)
            s += f"P({xp:g}) = Σ f(xᵢ)·Lᵢ(xp) = {val:.8f}\n\n"

    elif metodo == I_DD:
        t = diferencias_divididas(xs, ys)
        maxk = min(orden, n - 1)
        enc = ["i", "x", "f(x)"] + [f"orden {k}" for k in range(1, n)]
        filas = []
        for i in range(n):
            fila = [i, xs[i], ys[i]]
            for k in range(1, n):
                fila.append(t[k][i] if i <= n - 1 - k else None)
            filas.append(fila)
        s += "TABLA DE DIFERENCIAS DIVIDIDAS\n"
        s += tabla_generica(enc, filas, ancho=12, dec=6)
        if orden > n - 1:
            s += (f"\n(Con {n} puntos el orden máximo es {n - 1}; "
                  f"se usa orden {maxk}.)\n")
        s += ("\nP(x) = f[x₀] + f[x₀,x₁](x−x₀) + f[x₀,x₁,x₂](x−x₀)(x−x₁) + …\n"
              "(se usan los primeros puntos, ordenados por x)\n\n")
        for xp in xps:
            out = newton_dd(xs, t, xp, maxk)
            s += f"xp = {xp:g}\n" + _resumen_ordenes(out, xp) + "\n"

    if fuera:
        s += ("Aviso: " + ", ".join(f"{v:g}" for v in fuera) +
              " está fuera del rango de los datos "
              f"[{xs[0]:g}, {xs[-1]:g}] (extrapolación: menos confiable).\n")
    return s


# =====================================================================
# PROYECCIONES (mínimos cuadrados) Y SERIES DE TIEMPO
# =====================================================================

P_LIN = "Lineal"
P_EXP = "Exponencial"
P_POT = "Potencial"
P_CUA = "Cuadrática"
P_SER = "Series de Tiempo"


def ajuste_lineal(xs, ys):
    n = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    den = n * sxx - sx ** 2
    if abs(den) < 1e-14:
        raise ValueError("Los valores de x no pueden ser todos iguales.")
    b = (n * sxy - sx * sy) / den
    a = (sy - b * sx) / n
    return a, b


def correlacion(xs, ys):
    n = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    syy = sum(y * y for y in ys)
    sxy = sum(x * y for x, y in zip(xs, ys))
    den = math.sqrt(max((n * sxx - sx ** 2) * (n * syy - sy ** 2), 0.0))
    return None if den == 0 else (n * sxy - sx * sy) / den


def ajuste_cuadratico(xs, ys):
    n = len(xs)
    S = [sum(x ** k for x in xs) for k in range(5)]
    T = [sum((x ** k) * y for x, y in zip(xs, ys)) for k in range(3)]
    M = [[S[0], S[1], S[2], T[0]],
         [S[1], S[2], S[3], T[1]],
         [S[2], S[3], S[4], T[2]]]
    try:
        _, sol, _ = gauss_pivoteo(M)
    except ValueError:
        raise ValueError("No se puede ajustar la parábola: use al menos 3 "
                         "valores de x distintos.")
    return sol, M


def r_cuadrado(ys, est):
    media = sum(ys) / len(ys)
    ss_tot = sum((y - media) ** 2 for y in ys)
    ss_res = sum((y - e) ** 2 for y, e in zip(ys, est))
    return None if ss_tot == 0 else 1 - ss_res / ss_tot


def texto_regresion(metodo, xs, ys, xproy):
    n = len(xs)
    if len(xs) != len(ys) or n < 2:
        raise ValueError("Ingrese al menos 2 pares de datos (x, y).")
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x*x for x in xs)
    syy = sum(y*y for y in ys)
    sxy = sum(x*y for x, y in zip(xs, ys))
    s = f"METODO DE PROYECCION: {metodo.upper()}\nNumero de datos n = {n}\n\n"

    if metodo == P_LIN:
        a, b = ajuste_lineal(xs, ys)
        r = correlacion(xs, ys)
        s += "TABLA DE CALCULO\n"
        filas = [(i+1, xs[i], ys[i], ys[i]**2, xs[i]**2, xs[i]*ys[i])
                 for i in range(n)]
        filas.append(("Σ", sx, sy, syy, sxx, sxy))
        s += tabla_generica(["N°", "X", "Y", "Y²", "X²", "XY"], filas, ancho=12, dec=5)
        den = n*sxx-sx**2
        s += "\nFORMULAS DEL PDF\n"
        s += "a = (ΣY·ΣX² − ΣX·ΣXY) / (n·ΣX² − (ΣX)²)\n"
        s += "b = (n·ΣXY − ΣX·ΣY) / (n·ΣX² − (ΣX)²)\n"
        s += "r = [n·ΣXY − ΣX·ΣY] / √[(n·ΣX² − (ΣX)²)(n·ΣY² − (ΣY)²)]\n\n"
        s += f"a = {a:.8f}\nb = {b:.8f}\n"
        s += f"Ecuacion de estimacion: Ye = {a:.6f} + ({b:.6f})X\n"
        if r is not None: s += f"Coeficiente de correlacion r = {r:.8f}\n"
        f = lambda x: a+b*x

    elif metodo in (P_EXP, P_POT):
        if any(y <= 0 for y in ys) or (metodo == P_POT and any(x <= 0 for x in xs)):
            raise ValueError("Para los logaritmos todos los datos requeridos deben ser positivos.")
        logx = [math.log10(x) for x in xs] if metodo == P_POT else xs[:]
        logy = [math.log10(y) for y in ys]
        sx1, sy1 = sum(logx), sum(logy)
        sx2 = sum(x*x for x in logx)
        sy2 = sum(y*y for y in logy)
        sxy1 = sum(x*y for x,y in zip(logx,logy))
        A, B = ajuste_lineal(logx, logy)
        a, b = 10**A, B
        s += "TABLA DE TRANSFORMACION (LOGARITMO BASE 10)\n"
        if metodo == P_EXP:
            filas=[(i+1,xs[i],ys[i],logy[i],xs[i]**2,logy[i]**2,xs[i]*logy[i]) for i in range(n)]
            filas.append(("Σ",sx,sy,None,sxx,sy2,sxy1))
            s += tabla_generica(["N°","X","Y","Log Y","X²","(Log Y)²","X·Log Y"],filas,ancho=12,dec=5)
            s += "\nModelo: Log Y = A + B·X\n"
            s += "A = (ΣLogY·ΣX² − ΣX·ΣXLogY)/(n·ΣX² − (ΣX)²)\n"
            s += "B = (n·ΣXLogY − ΣX·ΣLogY)/(n·ΣX² − (ΣX)²)\n"
            f = lambda x: 10**(A+B*x)
            ecuacion = f"Y = 10^({A:.6f} + {B:.6f}X)"
            r = correlacion(xs,logy)
        else:
            filas=[(i+1,xs[i],ys[i],logx[i],logy[i],logx[i]**2,logy[i]**2,logx[i]*logy[i]) for i in range(n)]
            filas.append(("Σ",sx,sy,sx1,sy1,sx2,sy2,sxy1))
            s += tabla_generica(["N°","X","Y","Log X","Log Y","(Log X)²","(Log Y)²","LogX·LogY"],filas,ancho=11,dec=5)
            s += "\nModelo: Log Y = A + B·Log X\n"
            s += "A = (ΣLogY·Σ(LogX)² − ΣLogX·Σ(LogX·LogY))/(n·Σ(LogX)² − (ΣLogX)²)\n"
            s += "B = (n·Σ(LogX·LogY) − ΣLogX·ΣLogY)/(n·Σ(LogX)² − (ΣLogX)²)\n"
            f = lambda x: 10**A * x**B
            ecuacion = f"Y = 10^({A:.6f}) · X^{B:.6f}"
            r = correlacion(logx,logy)
        s += f"\nA = {A:.8f}\nB = {B:.8f}\na = antilog(A) = {a:.8f}\nb = {b:.8f}\n"
        s += f"Ecuacion de estimacion: {ecuacion}\n"
        if r is not None: s += f"Correlacion r = {r:.8f}\n"

    elif metodo == P_CUA:
        if n < 3: raise ValueError("Para la cuadratica ingrese al menos 3 puntos.")
        (a,b,c), M = ajuste_cuadratico(xs,ys)
        f=lambda x:a+b*x+c*x*x
        filas=[(i+1,xs[i],ys[i],xs[i]**2,xs[i]**3,xs[i]**4,xs[i]*ys[i],xs[i]**2*ys[i],ys[i]**2) for i in range(n)]
        sumrow=("Σ",sx,sy,sum(x**2 for x in xs),sum(x**3 for x in xs),sum(x**4 for x in xs),sxy,sum(x*x*y for x,y in zip(xs,ys)),syy)
        s += "TABLA DE CALCULO\n"+tabla_generica(["N°","X","Y","X²","X³","X⁴","XY","X²Y","Y²"],filas+[sumrow],ancho=11,dec=5)
        s += "\nMODELO: Ye = a + bX + cX²\n"
        s += "SISTEMA DE ECUACIONES NORMALES\n"
        s += "n·a + ΣX·b + ΣX²·c = ΣY\nΣX·a + ΣX²·b + ΣX³·c = ΣXY\nΣX²·a + ΣX³·b + ΣX⁴·c = ΣX²Y\n\n"
        s += "Matriz de coeficientes y términos independientes:\n"+formato_matriz(M)+"\n"
        A0=[fila[:3] for fila in M]
        def det3(A):
            return (A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])
                    -A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
                    +A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))
        delta=det3(A0)
        da=det3([[M[i][3] if j==0 else A0[i][j] for j in range(3)] for i in range(3)])
        db=det3([[M[i][3] if j==1 else A0[i][j] for j in range(3)] for i in range(3)])
        dc=det3([[M[i][3] if j==2 else A0[i][j] for j in range(3)] for i in range(3)])
        s += "Regla de Cramer (determinantes):\n"
        s += f"Δ = {delta:.8f}\nΔa = {da:.8f}\nΔb = {db:.8f}\nΔc = {dc:.8f}\n"
        s += f"a = Δa/Δ = {a:.8f}\nb = Δb/Δ = {b:.8f}\nc = Δc/Δ = {c:.8f}\n"
        s += f"Ecuacion: Ye = {a:.6f} + ({b:.6f})X + ({c:.6f})X²\n"

    est=[f(x) for x in xs]
    r2=r_cuadrado(ys,est)
    if r2 is not None: s += f"\nCoeficiente de determinacion R² = {r2:.8f}\n"
    s += "\nTABLA DE ESTIMACION\n"
    s += tabla_generica(["X","Y real","Ye estimado","Error"],[(xs[i],ys[i],est[i],ys[i]-est[i]) for i in range(n)],ancho=14,dec=5)
    if xproy:
        s += "\nPROYECCIONES\n"
        if metodo == P_POT and any(x<=0 for x in xproy): raise ValueError("En el modelo potencial X debe ser positivo.")
        s += tabla_generica(["X a proyectar","Ye proyectado"],[(x,f(x)) for x in xproy],ancho=16,dec=5)
    return s


def texto_serie_tiempo(ys, k, m):
    """Series de tiempo con el procedimiento de la hoja Series Tiempo (ciclo de 4)."""
    n=len(ys)
    if n<8: raise ValueError("Ingrese al menos 8 datos; el ejemplo del Excel trabaja con períodos estacionales de 4.")
    if m<0: raise ValueError("Los períodos a proyectar no pueden ser negativos.")
    temporada=4
    nombres=["Enero","Febrero","Marzo","Abril"]
    # Promedios móviles de cuatro períodos y promedios móviles centrados.
    pm=[None]*n
    for i in range(n-temporada+1): pm[i+2]=sum(ys[i:i+temporada])/temporada
    pc=[None]*n
    for i in range(n-3):
        if pm[i+2] is not None and pm[i+3] is not None:
            pc[i+2]=(pm[i+2]+pm[i+3])/2
    fe=[None]*n
    for i in range(n):
        if pc[i] not in (None,0): fe[i]=ys[i]/pc[i]
    ie=[]
    for q in range(temporada):
        vals=[fe[i] for i in range(q,n,temporada) if fe[i] is not None]
        ie.append(sum(vals)/len(vals) if vals else 1.0)
    de=[ys[i]/ie[i%temporada] for i in range(n)]
    ts=list(range(1,n+1))
    a,b=ajuste_lineal(ts,de)
    te=[a+b*t for t in ts]
    pron=[te[i]*ie[i%temporada] for i in range(n)]
    s=(f"SERIES DE TIEMPO — PROCEDIMIENTO DEL EXCEL\n"
       f"Períodos históricos: {n} | Ciclo estacional: 4 períodos\n\n")
    s += "1) PROMEDIO MOVIL (PM) = suma de 4 demandas consecutivas / 4\n"
    s += "2) PROMEDIO CENTRAL (PC) = promedio de dos PM consecutivos\n"
    s += "3) FACTOR ESTACIONAL (FE) = Demanda actual (Y) / PC\n"
    s += "4) INDICE ESTACIONAL (IE) = promedio de los FE del mismo período estacional\n"
    s += "5) DATOS DESESTACIONALIZADOS (DE) = Y / IE\n"
    s += "6) TENDENCIA (TE): regresión lineal de DE respecto al número de período X\n"
    s += "7) PRONOSTICO = TE × IE correspondiente al período\n\n"
    filas=[]
    for i in range(n):
        filas.append((ts[i],nombres[i%4],ys[i],pm[i],pc[i],fe[i],ie[i%4],de[i],te[i],pron[i]))
    s += "TABLA DE SERIES DE TIEMPO\n"
    s += tabla_generica(["X","Periodo","Y","PM","PC","FE","IE","DE","TE","Pronostico"],filas,ancho=12,dec=4)
    s += "\nINDICES ESTACIONALES\n"
    s += tabla_generica(["Periodo estacional","IE"],[(nombres[i],ie[i]) for i in range(4)],ancho=18,dec=6)
    s += "\nREGRESION LINEAL SOBRE LOS DATOS DESESTACIONALIZADOS\n"
    s += f"ΣX = {sum(ts):.6f} | ΣDE = {sum(de):.6f} | ΣX² = {sum(t*t for t in ts):.6f} | ΣX·DE = {sum(t*y for t,y in zip(ts,de)):.6f}\n"
    s += f"a = {a:.8f}\nb = {b:.8f}\nTE = {a:.6f} + ({b:.6f})X\n"
    if m:
        frows=[]
        for j in range(1,m+1):
            t=n+j; est=a+b*t; indice=ie[(t-1)%4]
            frows.append((t,nombres[(t-1)%4],est,indice,est*indice))
        s += f"\nPRONOSTICO DE LOS SIGUIENTES {m} PERIODOS\n"
        s += tabla_generica(["X","Periodo","TE","IE","Pronostico = TE×IE"],frows,ancho=17,dec=4)
    return s


# =====================================================================
# GRAFICOS DE PROYECCIONES Y GRAFICADOR INDEPENDIENTE
# =====================================================================

def mostrar_grafico_proyeccion(parent, metodo, xs, ys, xproy):
    from matplotlib.figure import Figure

    figura = Figure(figsize=(8.5, 5.5), dpi=100)
    ax = figura.add_subplot(111)
    ax.scatter(xs, ys, color="#d35400", s=48, label="Datos reales", zorder=4)

    if metodo == P_LIN:
        a, b = ajuste_lineal(xs, ys)
        f = lambda x: a + b*x
        ecuacion = f"Y = {a:.4g} + ({b:.4g})X"
    elif metodo in (P_EXP, P_POT):
        lx = [math.log10(x) for x in xs] if metodo == P_POT else xs
        ly = [math.log10(y) for y in ys]
        A, B = ajuste_lineal(lx, ly)
        if metodo == P_EXP:
            f = lambda x: 10**(A+B*x)
            ecuacion = f"Y = 10^({A:.4g} + {B:.4g}X)"
        else:
            f = lambda x: (10**A) * x**B
            ecuacion = f"Y = {10**A:.4g} X^{B:.4g}"
    elif metodo == P_CUA:
        (a, b, c), _ = ajuste_cuadratico(xs, ys)
        f = lambda x: a+b*x+c*x*x
        ecuacion = f"Y = {a:.4g} + ({b:.4g})X + ({c:.4g})X²"
    else:
        ax.plot(range(1, len(ys)+1), ys, marker="o", label="Serie histórica")
        ax.set_xlabel("Período")
        ax.set_ylabel("Valor")
        ax.set_title("Serie de tiempo: datos históricos")
        ax.grid(True, linestyle=":", alpha=.6)
        ax.legend()
        return figura
        return

    xmin = min(xs + xproy) if xproy else min(xs)
    xmax = max(xs + xproy) if xproy else max(xs)
    margen = max((xmax-xmin)*.12, .5)
    inicio, fin = xmin-margen, xmax+margen
    px, py = [], []
    for i in range(501):
        xx = inicio + (fin-inicio)*i/500
        try:
            yy = f(xx)
            if math.isfinite(yy) and abs(yy) < 1e10:
                px.append(xx); py.append(yy)
            else:
                px.append(xx); py.append(float('nan'))
        except Exception:
            px.append(xx); py.append(float('nan'))
    ax.plot(px, py, label=ecuacion, linewidth=2)
    if xproy:
        ax.scatter(xproy, [f(x) for x in xproy], marker="x", s=75,
                   color="#16803c", label="Proyecciones")
        for x in xproy:
            ax.annotate(f"({x:g}, {f(x):.3g})", (x, f(x)), xytext=(5, 7),
                        textcoords="offset points", fontsize=8)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_title("Método de proyección: " + metodo)
    ax.grid(True, linestyle=":", alpha=.6)
    ax.legend(loc="best")
    return figura


def mostrar_graficador(parent, ecuaciones, xmin, xmax):
    from matplotlib.figure import Figure
    figura = Figure(figsize=(9, 6), dpi=100)
    ax = figura.add_subplot(111)
    colores = ["#1769aa", "#d35400", "#16803c", "#8e44ad", "#8e6e23", "#c0392b"]
    for indice, expresion in enumerate(ecuaciones):
        px, py = [], []
        for i in range(801):
            x = xmin + (xmax-xmin)*i/800
            try:
                y = evaluar(expresion, x)
                if math.isfinite(y) and abs(y) < 1e9:
                    px.append(x); py.append(y)
                else:
                    px.append(x); py.append(float('nan'))
            except Exception:
                px.append(x); py.append(float('nan'))
        ax.plot(px, py, color=colores[indice % len(colores)],
                linewidth=1.9, label=f"y = {expresion}")
    ax.axhline(0, color="black", linewidth=.8)
    ax.axvline(0, color="black", linewidth=.7)
    ax.grid(True, linestyle=":", alpha=.6)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title("Gráfica de funciones")
    ax.legend(loc="best")
    return figura


# =====================================================================
# Clase principal


# =====================================================================
# DIFERENCIACIÓN E INTEGRACIÓN NUMÉRICA (desarrollo paso a paso)
# + DATOS PARA EL GRAFICADOR INTERACTIVO
# =====================================================================

DF_PRO = "Progresiva"
DF_REG = "Regresiva"
DF_CEN = "Central"
DF_TOD = "Todas (comparar)"

IT_TRA = "Trapecio"
IT_S13 = "Simpson 1/3"
IT_S13E = "Simpson 1/3 Extendido"
IT_S38 = "Simpson 3/8"

PALETA = ["#1769aa", "#d35400", "#16803c", "#8e44ad", "#8e6e23", "#c0392b"]
_SEP = "─" * 70
_DOB = "═" * 70


def numero_exp(texto):
    """Número con coma o punto; también acepta constantes: pi/2, 2*pi..."""
    texto = str(texto).strip()
    if not texto:
        raise ValueError("Hay un campo numérico vacío.")
    try:
        return numero(texto)
    except ValueError:
        try:
            return float(evaluar_vars(texto, {}))
        except (ValueError, TypeError):
            raise ValueError(f"«{texto}» no es un número válido.")


def _sust(funcion, valor):
    """Escribe la función con x reemplazada por (valor)."""
    return re.sub(r"(?<![A-Za-z_])x(?![A-Za-z_])", f"({valor:.6g})", funcion)


def _derivada_n(funcion, x, orden, s):
    f = lambda t: evaluar(funcion, t)
    if orden == 2:
        return (f(x + s) - 2 * f(x) + f(x - s)) / s ** 2
    if orden == 3:
        return (f(x + 2 * s) - 2 * f(x + s) + 2 * f(x - s) - f(x - 2 * s)) / (2 * s ** 3)
    return (f(x + 2 * s) - 4 * f(x + s) + 6 * f(x)
            - 4 * f(x - s) + f(x - 2 * s)) / s ** 4


def _max_derivada(funcion, a, b, orden):
    """Máximo de |f^(orden)| sobre [a, b] (estimado por muestreo)."""
    try:
        s = abs(b - a) / 200
        xs = [a + 2 * s + (abs(b - a) - 4 * s) * i / 40 for i in range(41)]
        return max(abs(_derivada_n(funcion, x, orden, s)) for x in xs)
    except Exception:
        return None


# ---------------------- datos para el graficador ----------------------

def _num(v):
    return float(f"{v:.9g}")


def _muestras(f, a, b, n):
    n = max(50, min(int(n), 4000))
    xs, ys = [], []
    for i in range(n):
        x = a + (b - a) * i / (n - 1)
        try:
            y = f(x)
            ok = (isinstance(y, (int, float)) and math.isfinite(y)
                  and abs(y) < 1e9)
        except Exception:
            ok = False
        xs.append(_num(x))
        ys.append(_num(y) if ok else None)
    return xs, ys


def curva(expr, a, b, n=800, color=None, etiqueta=None, dash=False):
    """Curva re-muestreable: el navegador puede pedir más puntos al hacer zoom."""
    xs, ys = _muestras(lambda x: evaluar(expr, x), a, b, n)
    c = dict(e=expr, x=xs, y=ys, l=etiqueta or f"y = {expr}")
    if color:
        c["c"] = color
    if dash:
        c["dash"] = True
    return c


def curva_func(f, a, b, etiqueta, color=None, n=1200):
    """Curva fija (no se re-muestrea) a partir de una función de Python."""
    xs, ys = _muestras(f, a, b, n)
    c = dict(x=xs, y=ys, l=etiqueta)
    if color:
        c["c"] = color
    return c


def muestrear(expresiones, a, b, n=800):
    """Respuesta de la ruta /muestrear: nuevos puntos para cada expresión."""
    if not (math.isfinite(a) and math.isfinite(b) and a < b):
        raise ValueError("Rango de x no válido.")
    out = []
    for e in expresiones:
        xs, ys = _muestras(lambda x, e=e: evaluar(e, x), a, b, n)
        out.append(dict(x=xs, y=ys))
    return out


def plot_graficador(ecuaciones, a, b, raices=None):
    capas = []
    if raices:
        capas.append(dict(t="puntos", c="#198754", l="Cruces con el eje X", r=5,
                          pts=[[r, 0, f"x≈{r:.4g}"] for r in raices]))
    return dict(titulo="Gráfica de funciones", a=a, b=b, capas=capas,
                curvas=[curva(e, a, b, color=PALETA[i % len(PALETA)])
                        for i, e in enumerate(ecuaciones)])


def plot_ecuacion(funcion, metodo, datos):
    """Gráfico interactivo del método (misma información que la imagen anterior)."""
    refs = [v for v in datos.get("iteraciones", [])
            if isinstance(v, (int, float)) and math.isfinite(v)]
    refs.append(datos.get("raiz", 0))
    for k in ("a", "b"):
        if datos.get(k) is not None:
            refs.append(datos[k])
    lo, hi = min(refs), max(refs)
    marg = max((hi - lo) * 0.35, 2.0)
    xmin, xmax = lo - marg, hi + marg
    if xmin == xmax:
        xmin, xmax = xmin - 5, xmax + 5

    curvas = [curva(funcion, xmin, xmax, color=PALETA[0],
                    etiqueta=f"f(x) = {funcion}")]
    capas = []
    its = [v for v in datos.get("iteraciones", []) if math.isfinite(v)]
    g = datos.get("g")

    try:
        if metodo == "Punto Fijo" and g:
            curvas.append(curva(g, xmin, xmax, color=PALETA[1],
                                etiqueta=f"g(x) = {g}"))
            curvas.append(curva("x", xmin, xmax, color="#555555",
                                etiqueta="y = x", dash=True))
            xa, tela = datos.get("a"), []
            for xs_ in its[:40]:
                ya = evaluar(g, xa)
                tela += [[xa, xa], [xa, ya], [xs_, ya]]
                xa = xs_
            if tela:
                capas.append(dict(t="linea", c="#2e8b57", l="Telaraña", w=1.2,
                                  pts=tela))
        elif metodo in ("Newton-Raphson", "Newton de Segundo Orden"):
            for xk in its[:12]:
                fk, d1 = evaluar(funcion, xk), derivada(funcion, xk)
                if metodo == "Newton-Raphson":
                    capas.append(dict(t="linea", c="#e07a1f", w=1.2, a=.6,
                                      pts=[[xmin, fk + d1 * (xmin - xk)],
                                           [xmax, fk + d1 * (xmax - xk)]]))
                else:
                    d2 = derivada2(funcion, xk)
                    capas.append(dict(
                        t="linea", c="#e07a1f", w=1.2, a=.6,
                        pts=[[u, fk + d1 * (u - xk) + .5 * d2 * (u - xk) ** 2]
                             for u in [xmin + (xmax - xmin) * j / 80 for j in range(81)]]))
            capas.append(dict(t="puntos", c="#e07a1f", l="Iteraciones", r=3.5,
                              pts=[[xk, evaluar(funcion, xk)] for xk in its[:40]]))
        elif metodo in ("Secante", "Regula Falsi (Posición Falsa)", "Bisección"):
            pares = datos.get("pares" if metodo == "Secante" else "intervalos", [])
            if metodo != "Bisección":
                for l, r in pares[:15]:
                    capas.append(dict(t="linea", c="#e07a1f", w=1.2, a=.7,
                                      pts=[[l, evaluar(funcion, l)],
                                           [r, evaluar(funcion, r)]]))
            capas.append(dict(t="puntos", c="#e07a1f", l="Aproximaciones", r=3.5,
                              pts=[[xk, evaluar(funcion, xk)] for xk in its[:40]]))
    except Exception:
        pass

    raiz = datos.get("raiz")
    if raiz is not None and math.isfinite(raiz):
        capas.append(dict(t="puntos", c="#198754", l="Raíz aproximada", r=6,
                          pts=[[raiz, 0, f"x≈{raiz:.5f}"]]))
    return dict(titulo="Método de " + metodo, a=xmin, b=xmax,
                curvas=curvas, capas=capas)


def plot_proyeccion(metodo, xs, ys, xproy):
    datos = dict(t="puntos", c="#d35400", l="Datos reales", r=5,
                 pts=[[x, y] for x, y in zip(xs, ys)])
    if metodo == P_SER:
        n = len(ys)
        return dict(titulo="Serie de tiempo: datos históricos", a=1, b=max(n, 2),
                    curvas=[],
                    capas=[dict(t="linea", c="#1769aa", l="Serie histórica", w=2,
                                pts=[[i + 1, y] for i, y in enumerate(ys)]),
                           dict(datos, pts=[[i + 1, y] for i, y in enumerate(ys)])])

    if metodo == P_LIN:
        a, b = ajuste_lineal(xs, ys)
        f = lambda x: a + b * x
        etq = f"Y = {a:.4g} + ({b:.4g})X"
    elif metodo in (P_EXP, P_POT):
        lx = [math.log10(x) for x in xs] if metodo == P_POT else xs
        A, B = ajuste_lineal(lx, [math.log10(y) for y in ys])
        if metodo == P_EXP:
            f = lambda x: 10 ** (A + B * x)
            etq = f"Y = 10^({A:.4g} + {B:.4g}X)"
        else:
            f = lambda x: (10 ** A) * x ** B
            etq = f"Y = {10 ** A:.4g} X^{B:.4g}"
    else:
        (a, b, c), _ = ajuste_cuadratico(xs, ys)
        f = lambda x: a + b * x + c * x * x
        etq = f"Y = {a:.4g} + ({b:.4g})X + ({c:.4g})X²"

    todos = list(xs) + list(xproy)
    lo, hi = min(todos), max(todos)
    marg = max((hi - lo) * .12, .5)
    capas = [datos]
    if xproy:
        capas.append(dict(t="puntos", c="#16803c", l="Proyecciones", r=6,
                          pts=[[x, f(x), f"({x:g}, {f(x):.3g})"] for x in xproy]))
    span = hi - lo + 2 * marg
    return dict(titulo="Método de proyección: " + metodo,
                a=lo - marg, b=hi + marg, capas=capas,
                curvas=[curva_func(f, lo - marg - 2 * span, hi + marg + 2 * span,
                                   etq, PALETA[0])])


# ---------------------------- diferenciación -------------------------

_DF_INFO = {
    DF_PRO: ("f'(x₀) ≈ [f(x₀+h) − f(x₀)] / h", "O(h)",
             "Error de truncamiento ≈ (h/2)·|f''(ξ)|", 2, 2),
    DF_REG: ("f'(x₀) ≈ [f(x₀) − f(x₀−h)] / h", "O(h)",
             "Error de truncamiento ≈ (h/2)·|f''(ξ)|", 2, 2),
    DF_CEN: ("f'(x₀) ≈ [f(x₀+h) − f(x₀−h)] / (2h)", "O(h²)",
             "Error de truncamiento ≈ (h²/6)·|f'''(ξ)|", 3, 6),
}
_DF_PUNTOS = {DF_PRO: (0, 1), DF_REG: (-1, 0), DF_CEN: (-1, 1)}


def _dif(m, funcion, x0, h):
    f = lambda x: evaluar(funcion, x)
    if m == DF_PRO:
        return (f(x0 + h) - f(x0)) / h
    if m == DF_REG:
        return (f(x0) - f(x0 - h)) / h
    return (f(x0 + h) - f(x0 - h)) / (2 * h)


def texto_diferenciacion(metodo, funcion, x0, h, exacta=""):
    """Devuelve (resultado, nota, texto, plot) con el desarrollo paso a paso."""
    if h <= 0:
        raise ValueError("El paso h debe ser mayor que 0.")

    metodos = [DF_PRO, DF_REG, DF_CEN] if metodo == DF_TOD else [metodo]
    usados = sorted({k for m in metodos for k in _DF_PUNTOS[m]})
    nom = {-1: "x₀−h", 0: "x₀", 1: "x₀+h"}
    fv = {k: evaluar(funcion, x0 + k * h) for k in usados}

    if exacta.strip():
        ref, origen = evaluar(exacta.strip(), x0), "f'(x) exacta ingresada"
    else:
        try:
            ref = derivada(funcion, x0)
            origen = "referencia numérica (derivada central con h = 10⁻⁶)"
        except ValueError:
            ref, origen = None, ""

    L = ["DIFERENCIACIÓN NUMÉRICA — " + (
        "comparación de las tres fórmulas" if len(metodos) > 1
        else "diferencia " + metodo.lower()), _DOB]

    L += ["", "PASO 1. DATOS", _SEP,
          f"  f(x) = {funcion}", f"  x₀   = {x0:g}", f"  h    = {h:g}"]

    L += ["", "PASO 2. FÓRMULA Y ORDEN DEL ERROR", _SEP]
    for m in metodos:
        frm, orden, trunc, _, _ = _DF_INFO[m]
        L += [f"  {m.upper()}", f"    {frm}", f"    Orden del error: {orden}",
              f"    {trunc}"]

    L += ["", "PASO 3. PUNTOS Y EVALUACIÓN DE LA FUNCIÓN", _SEP]
    for k in usados:
        xk = x0 + k * h
        L += [f"  {nom[k]} = {xk:.6g}",
              f"  f({nom[k]}) = {_sust(funcion, xk)}",
              f"          = {fv[k]:.6f}", ""]
    L.pop()

    L += ["", "PASO 4. CÁLCULO DE LA DERIVADA", _SEP]
    val = {}
    for m in metodos:
        if m == DF_PRO:
            v = (fv[1] - fv[0]) / h
            num, den = f"{fv[1]:.6f} − {fv[0]:.6f}", f"{h:g}"
        elif m == DF_REG:
            v = (fv[0] - fv[-1]) / h
            num, den = f"{fv[0]:.6f} − {fv[-1]:.6f}", f"{h:g}"
        else:
            v = (fv[1] - fv[-1]) / (2 * h)
            num, den = f"{fv[1]:.6f} − {fv[-1]:.6f}", f"(2·{h:g})"
        val[m] = v
        L += [f"  {m.upper()}", f"    {_DF_INFO[m][0]}",
              f"    = ({num}) / {den}", f"    = {v:.6f}", ""]
    L.pop()

    L += ["", "PASO 5. ERRORES", _SEP]
    err = {}
    if ref is None:
        L += ["  No se pudo calcular el valor de comparación (la función no se",
              "  puede evaluar cerca de x₀). Ingrese f'(x) exacta para ver el error."]
    else:
        L += [f"  Valor verdadero (Vv): f'(x₀) = {ref:.6f}   [{origen}]", ""]
        s = 0.01 * max(1.0, abs(x0))
        for m in metodos:
            ea = abs(ref - val[m])
            err[m] = ea
            L += [f"  {m.upper()}   (Va = {val[m]:.6f})",
                  f"    Error absoluto   Ea = |Vv − Va| = |{ref:.6f} − {val[m]:.6f}| = {ea:.6f}"]
            if ref != 0:
                er = ea / abs(ref)
                L += [f"    Error relativo   Er = Ea/|Vv| = {er:.6f}",
                      f"    Error porcentual E% = Er·100 = {er * 100:.4f} %"]
            else:
                L += ["    Error relativo: no definido (Vv = 0)"]
            try:
                _, orden, _, ord_d, div = _DF_INFO[m]
                dn = abs(_derivada_n(funcion, x0, ord_d, s))
                coef = h / 2 if m != DF_CEN else h * h / 6
                sim = "f''" if ord_d == 2 else "f'''"
                L.append(f"    Truncamiento teórico ≈ {'h/2' if m != DF_CEN else 'h²/6'}"
                         f"·|{sim}(x₀)| = {coef:.6g}·{dn:.6g} = {coef * dn:.6f}"
                         "  (estimado)")
            except Exception:
                pass
            L.append("")
        L.pop()

        try:
            L += ["", "PASO 6. EFECTO DE h SOBRE EL ERROR", _SEP,
                  "  Se divide h entre 2 en cada fila; si el error cae ≈2 veces el",
                  "  método es de orden 1, si cae ≈4 veces es de orden 2.", ""]
            for m in metodos:
                L.append(f"  {m.upper()}")
                enc_d = "f'(x₀) aprox."
                L.append(f"    {'h':>10} {enc_d:>16} {'Error abs.':>14} {'Ea(h)/Ea(h/2)':>15}")
                previo = None
                for j in range(4):
                    hj = h / 2 ** j
                    vj = _dif(m, funcion, x0, hj)
                    ej = abs(ref - vj)
                    razon = f"{previo / ej:15.2f}" if previo and ej > 0 else f"{'---':>15}"
                    L.append(f"    {hj:10.6f} {vj:16.6f} {ej:14.6f} {razon}")
                    previo = ej
                L.append("")
            L.pop()
        except ValueError:
            pass

    # ------- resultado y gráfico
    if len(metodos) == 1:
        resultado = f"f'(x₀) ≈ {val[metodos[0]]:.6f}"
        nota = f"Diferencia {metodos[0].lower()}, h = {h:g}."
    elif ref is None:
        resultado = "   ".join(f"{m}: {val[m]:.6f}" for m in metodos)
        nota = "Sin valor de comparación no se puede elegir la mejor."
    else:
        mejor = min(err, key=err.get)
        resultado = f"Mejor aproximación: {mejor} = {val[mejor]:.6f}"
        nota = "Se comparan las tres fórmulas; gana la de menor error absoluto."

    plot = None
    try:
        ancho = 4 * h
        fx0 = fv[0] if 0 in fv else evaluar(funcion, x0)
        capas = [dict(t="puntos", c="#111111", r=4.5, l="Puntos usados",
                      pts=[[x0 + k * h, fv[k], nom[k]] for k in usados])]
        col = {DF_PRO: PALETA[1], DF_REG: PALETA[2], DF_CEN: PALETA[3]}
        for m in metodos:
            k1, k2 = _DF_PUNTOS[m]
            xa = x0 + k1 * h
            xb = x0 + k2 * h
            mp = val[m]
            capas.append(dict(
                t="linea", c=col[m], w=2, l=f"Secante {m.lower()} (m={mp:.4g})",
                pts=[[x0 - 2.5 * h, fv[k1] + mp * (x0 - 2.5 * h - xa)],
                     [x0 + 2.5 * h, fv[k1] + mp * (x0 + 2.5 * h - xa)]]))
        if ref is not None:
            capas.append(dict(t="linea", c="#777777", dash=True, w=1.6,
                              l=f"Tangente exacta (m={ref:.4g})",
                              pts=[[x0 - 2.5 * h, fx0 + ref * (-2.5 * h)],
                                   [x0 + 2.5 * h, fx0 + ref * (2.5 * h)]]))
        plot = dict(titulo="Diferenciación numérica: secantes frente a la tangente",
                    a=x0 - ancho, b=x0 + ancho, capas=capas,
                    curvas=[curva(funcion, x0 - ancho, x0 + ancho, color=PALETA[0],
                                  etiqueta=f"f(x) = {funcion}")])
    except Exception:
        plot = None

    return resultado, nota, "\n".join(L) + "\n", plot


# ----------------------------- integración ---------------------------

def _pesos_integracion(metodo, n):
    if metodo == IT_TRA:
        return [1] + [2] * (n - 1) + [1]
    if metodo in (IT_S13, IT_S13E):
        return [1] + [4 if i % 2 else 2 for i in range(1, n)] + [1]
    return [1] + [2 if i % 3 == 0 else 3 for i in range(1, n)] + [1]


def integrar_numerico(metodo, funcion, a, b, n):
    """Devuelve dict con h, nodos, f(nodos), pesos, factor, suma y valor."""
    if metodo == IT_S13:
        n = 2
    if n < 1 or n != int(n):
        raise ValueError("El número de intervalos n debe ser un entero positivo.")
    n = int(n)
    if n > 100000:
        raise ValueError("n es demasiado grande (máximo 100000).")
    if a == b:
        raise ValueError("Los límites a y b no pueden ser iguales.")
    if metodo == IT_S13E and n % 2:
        raise ValueError("Simpson 1/3 extendido necesita n par.")
    if metodo == IT_S38 and n % 3:
        raise ValueError("Simpson 3/8 necesita n múltiplo de 3.")

    h = (b - a) / n
    xs = [a + i * h for i in range(n + 1)]
    xs[-1] = b
    fx = [evaluar(funcion, x) for x in xs]
    pesos = _pesos_integracion(metodo, n)
    factor = {IT_TRA: h / 2, IT_S13: h / 3, IT_S13E: h / 3,
              IT_S38: 3 * h / 8}[metodo]
    suma = sum(p * y for p, y in zip(pesos, fx))
    return dict(n=n, h=h, x=xs, fx=fx, pesos=pesos,
                factor=factor, suma=suma, valor=factor * suma)


_FORMULA_INT = {
    IT_TRA: "I ≈ (h/2)·[ f(a) + 2·Σ f(xᵢ) + f(b) ]",
    IT_S13: "I ≈ (h/3)·[ f(a) + 4·f(x₁) + f(b) ]",
    IT_S13E: "I ≈ (h/3)·[ f(a) + 4·Σ f(x impares) + 2·Σ f(x pares) + f(b) ]",
    IT_S38: "I ≈ (3h/8)·[ f(a) + 3·Σ f(xᵢ, i no múltiplo de 3) "
            "+ 2·Σ f(xᵢ, i múltiplo de 3) + f(b) ]",
}

# (fórmula del error, orden de la derivada, constante, orden de h)
_ERR_INT = {
    IT_TRA: ("E ≤ (b−a)·h²/12 · máx|f''(x)|", 2, 12, 2),
    IT_S13: ("E ≤ (b−a)·h⁴/180 · máx|f⁗(x)|", 4, 180, 4),
    IT_S13E: ("E ≤ (b−a)·h⁴/180 · máx|f⁗(x)|", 4, 180, 4),
    IT_S38: ("E ≤ (b−a)·h⁴/80 · máx|f⁗(x)|", 4, 80, 4),
}


def _lagrange(px, py, x):
    tot = 0.0
    for i in range(len(px)):
        t = py[i]
        for j in range(len(px)):
            if i != j:
                t *= (x - px[j]) / (px[i] - px[j])
        tot += t
    return tot


def _plot_integracion(metodo, funcion, a, b, r):
    n, xs, fx = r["n"], r["x"], r["fx"]
    capas = []
    col = {IT_TRA: PALETA[1], IT_S13: PALETA[2], IT_S13E: PALETA[2],
           IT_S38: PALETA[3]}[metodo]
    nombre = {IT_TRA: "Trapecios", IT_S13: "Parábolas (Simpson 1/3)",
              IT_S13E: "Parábolas (Simpson 1/3)",
              IT_S38: "Cúbicas (Simpson 3/8)"}[metodo]
    if n <= 300:
        pol = []
        if metodo == IT_TRA:
            for i in range(n):
                pol.append([[xs[i], 0], [xs[i], fx[i]],
                            [xs[i + 1], fx[i + 1]], [xs[i + 1], 0]])
        else:
            paso = 2 if metodo != IT_S38 else 3
            for i in range(0, n, paso):
                px, py = xs[i:i + paso + 1], fx[i:i + paso + 1]
                k = 14 * paso
                arco = [[px[0] + (px[-1] - px[0]) * j / k,
                         _lagrange(px, py, px[0] + (px[-1] - px[0]) * j / k)]
                        for j in range(k + 1)]
                pol.append([[px[0], 0]] + arco + [[px[-1], 0]])
        for i, p in enumerate(pol):
            capas.append(dict(t="area", c=col, a=.28, pts=p,
                              **({"l": nombre} if i == 0 else {})))
    capas.append(dict(t="puntos", c="#111111", r=3.5, l="Nodos xᵢ",
                      pts=[[x, y] for x, y in zip(xs, fx)] if n <= 300 else []))
    L = b - a
    lo, hi = a - 0.06 * L, b + 0.06 * L
    return dict(titulo=f"Integración numérica: {metodo}", a=lo, b=hi,
                capas=capas,
                curvas=[curva(funcion, lo, hi, color=PALETA[0],
                              etiqueta=f"f(x) = {funcion}")])


def texto_integracion(metodo, funcion, a, b, n, real=None):
    """Devuelve (resultado, nota, texto, plot) con el desarrollo paso a paso."""
    r = integrar_numerico(metodo, funcion, a, b, n)
    n, h, xs, fx, pesos = r["n"], r["h"], r["x"], r["fx"], r["pesos"]
    if real is None:
        real = integrar_numerico(IT_S13E, funcion, a, b, 2000)["valor"]
        origen = "referencia numérica: Simpson 1/3 con n = 2000"
    else:
        origen = "valor ingresado"

    L = [f"INTEGRACIÓN NUMÉRICA — {metodo}", _DOB]
    L += ["", "PASO 1. DATOS", _SEP,
          f"  f(x) = {funcion}",
          f"  Límites: a = {a:.6g}    b = {b:.6g}",
          f"  Subintervalos: n = {n}"]

    L += ["", "PASO 2. PASO h", _SEP,
          "  h = (b − a) / n",
          f"  h = ({b:.6g} − ({a:.6g})) / {n}",
          f"  h = {h:.6f}"]

    L += ["", "PASO 3. NODOS Y EVALUACIÓN DE LA FUNCIÓN", _SEP,
          "  xᵢ = a + i·h"]
    if n <= 10:
        L.append("")
        for i in range(n + 1):
            L += [f"  x{i} = {xs[i]:.6g}",
                  f"  f(x{i}) = {_sust(funcion, xs[i])} = {fx[i]:.6f}"]
    L.append("")
    if n <= 60:
        filas = [[i, xi, yi, p] for i, (xi, yi, p) in enumerate(zip(xs, fx, pesos))]
        L.append(tabla_generica(["i", "xᵢ", "f(xᵢ)", "coef."], filas,
                                ancho=13, dec=6).rstrip("\n"))
    else:
        L.append(f"  (Tabla de nodos omitida: n = {n} > 60)")

    L += ["", "PASO 4. FÓRMULA Y SUSTITUCIÓN", _SEP,
          f"  {_FORMULA_INT[metodo]}", ""]
    f_h = {IT_TRA: "h/2", IT_S13: "h/3", IT_S13E: "h/3", IT_S38: "3h/8"}[metodo]
    L.append(f"  Factor = {f_h} = {r['factor']:.6f}")
    interiores = range(1, n)
    grupos = {}
    for i in interiores:
        grupos.setdefault(pesos[i], []).append(i)
    trozos = [f"f(a)={fx[0]:.6f}"]
    suma_txt = [f"{fx[0]:.6f}"]
    for w in sorted(grupos):
        S = sum(fx[i] for i in grupos[w])
        L.append(f"  Σ con coeficiente {w}: " + (
            " + ".join(f"f(x{i})" for i in grupos[w]) if len(grupos[w]) <= 6
            else f"{len(grupos[w])} nodos") + f" = {S:.6f}")
        trozos.append(f"{w}·({S:.6f})")
        suma_txt.append(f"{w}·{S:.6f}")
    trozos.append(f"f(b)={fx[-1]:.6f}")
    suma_txt.append(f"{fx[-1]:.6f}")
    L += [f"  I ≈ {r['factor']:.6f} · [ {' + '.join(trozos)} ]",
          f"  I ≈ {r['factor']:.6f} · [ {r['suma']:.6f} ]"]

    L += ["", "PASO 5. RESULTADO", _SEP,
          f"  I ≈ {r['valor']:.6f}"]

    ea = abs(real - r["valor"])
    L += ["", "PASO 6. ERRORES", _SEP,
          f"  Valor verdadero (Vv) = {real:.6f}   [{origen}]",
          f"  Valor aproximado (Va) = {r['valor']:.6f}", "",
          f"  Error absoluto   Ea = |Vv − Va| = |{real:.6f} − {r['valor']:.6f}| = {ea:.6f}"]
    if real != 0:
        er = ea / abs(real)
        L += [f"  Error relativo   Er = Ea/|Vv| = {er:.6f}",
              f"  Error porcentual E% = Er·100 = {er * 100:.4f} %"]
    else:
        L.append("  Error relativo: no definido (Vv = 0)")

    frm, orden_d, cte, orden_h = _ERR_INT[metodo]
    mx = _max_derivada(funcion, min(a, b), max(a, b), orden_d)
    L += ["", f"  Cota teórica del error de truncamiento (estimada):",
          f"    {frm}   →   orden O(h{'²' if orden_h == 2 else '⁴'})"]
    if mx is not None:
        cota = abs(b - a) * h ** orden_h / cte * mx
        L += [f"    máx|f^({orden_d})| ≈ {mx:.6g}",
              f"    E ≤ {abs(b - a):.6g}·{h:.6g}^{orden_h}/{cte} · {mx:.6g} = {cota:.6f}"]

    try:
        if n * 4 <= 4000:
            met_ref = IT_S13E if metodo == IT_S13 else metodo
            L += ["", "PASO 7. EFECTO DE n SOBRE EL ERROR", _SEP,
                  "  Se duplica n en cada fila; con un método de orden 2 el error cae ≈4",
                  "  veces y con uno de orden 4 cae ≈16 veces.", "",
                  f"  {'n':>6} {'h':>10} {'I aproximada':>16} {'Error abs.':>14} {'Ea(n)/Ea(2n)':>14}"]
            previo = None
            for j in range(3):
                nj = (2 if metodo == IT_S13 else n) * 2 ** j
                rj = integrar_numerico(met_ref, funcion, a, b, nj)
                ej = abs(real - rj["valor"])
                razon = f"{previo / ej:14.2f}" if previo and ej > 0 else f"{'---':>14}"
                L.append(f"  {nj:6d} {rj['h']:10.6f} {rj['valor']:16.6f} {ej:14.6f} {razon}")
                previo = ej
    except ValueError:
        pass

    try:
        plot = _plot_integracion(metodo, funcion, a, b, r)
    except Exception:
        plot = None

    return (f"Integral ≈ {r['valor']:.6f}",
            f"{metodo}, n = {n}, h = {h:.6f}.  Error absoluto = {ea:.6f}",
            "\n".join(L) + "\n", plot)
