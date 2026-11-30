#include <stdio.h>
#include <math.h>

/* ============================================================================
   DIFERENCIACION NUMERICA MEJORADA  (primera y segunda derivada)

   Se aproxima f'(x) o f''(x) con valores de f en nodos equiespaciados:
         h = (x_final - x0) / n          xi = x0 + i*h        i = 0, ..., n

   Se calculan las 3 direcciones con las formulas mejoradas ("version 2" del PDF):
   usan mas puntos que las basicas y por eso tienen mejor orden de error.

   PRIMERA DERIVADA f'(xi)                                          error (aprox = f' + T)
     ADELANTE : [ -f(xi+2) + 4 f(xi+1) - 3 f(xi) ] / (2h)           T = - f'''(xi)/3   * h^2  O(h^2)
     ATRAS    : [ 3 f(xi) - 4 f(xi-1) + f(xi-2) ] / (2h)            T = - f'''(xi)/3   * h^2  O(h^2)
     CENTRADA : [ -f(xi+2) + 8 f(xi+1) - 8 f(xi-1) + f(xi-2) ] / (12h)
                                                                    T = - f^(5)(xi)/30 * h^4  O(h^4)

   SEGUNDA DERIVADA f''(xi)                                         error (aprox = f'' + T)
     ADELANTE : [ -f(xi+3) + 4 f(xi+2) - 5 f(xi+1) + 2 f(xi) ] / h^2
                                                                    T = - 11/12 f''''(xi) * h^2  O(h^2)
     ATRAS    : [ 2 f(xi) - 5 f(xi-1) + 4 f(xi-2) - f(xi-3) ] / h^2
                                                                    T = - 11/12 f''''(xi) * h^2  O(h^2)
     CENTRADA : [ -f(xi+2) + 16 f(xi+1) - 30 f(xi) + 16 f(xi-1) - f(xi-2) ] / (12 h^2)
                                                                    T = - f^(6)(xi)/90 * h^4  O(h^4)

   Donde se puede calcular (nodos i = 0..n) y n minimo:
                       primera derivada                  segunda derivada
     ADELANTE : i = 0 .. n-2        (n >= 2)          i = 0 .. n-3        (n >= 3)
     ATRAS    : i = 2 .. n          (n >= 2)          i = 3 .. n          (n >= 3)
     CENTRADA : i = 2 .. n-2        (n >= 4)          i = 2 .. n-2        (n >= 4)

   Error:  e = exacta - aprox = -T        (e > 0 subestima, e < 0 sobreestima)
   El error teorico usa solo el primer termino de Taylor (sirve cuando h es chico).
   Si se divide h por 2:  O(h^2) -> el error se divide por 4;  O(h^4) -> por 16.

   Salida: por defecto solo DATOS, RESULTADO y el ERROR en el nodo pedido.
   Con VER_DETALLE 1 se agregan las tablas por nodo y la de convergencia.

   Es un metodo DIRECTO (no iterativo): no tiene tol ni max_iter.

   Compilar (ZinjaI usa gcc): gcc diferenciacion_mejorada.c -o diferenciacion_mejorada -lm
   ============================================================================ */

/* ============================================================================
   QUE CALCULAR  (cambiar este numero)
   ============================================================================ */
#define ORDEN_DERIV 1     /* 1 = f' (primera derivada),  2 = f'' (segunda derivada) */
#define VER_DETALLE 0     /* 0 = solo resultado y error en el nodo pedido;  1 = agrega tablas por nodo y convergencia */

/* ============================================================================
   FUNCION DEL EJERCICIO  (cambiar f y, si se quiere, sus derivadas, juntas)

   Ejemplo (el que esta activo):  f(x) = ln(x) + 1/x
       x0 = 1.5, x_final = 3.5, n = 4 (h = 0.5), nodo i = 2 (x = 2.5)
       f'(2.5) exacta = 0.24,   f''(2.5) exacta = -0.032
   ============================================================================ */
#define NOMBRE_F "f(x) = ln(x) + 1/x"

double f(double x)
{
    return log(x) + 1.0 / x;
}

/* Opcional: derivada k-esima exacta de f, fder(k, x), para calcular el error
   exacto y el teorico. Hace falta hasta k = ORDEN_DERIV para el error exacto y
   hasta k = ORDEN_DERIV + 4 para el teorico (si no se conoce una k, devolver
   un valor no finito, por ejemplo 1e308*10, y ese dato se muestra como n/d).
   Poner USAR_DERIV en 0 si no se conocen las derivadas. */
#define USAR_DERIV 1
double fder(int k, double x)
{
    /* d^k/dx^k de ln(x) = (-1)^(k-1) (k-1)! / x^k ;  de 1/x = (-1)^k k! / x^(k+1) */
    double fk1 = 1.0, fk = 1.0, signo = (k % 2 == 0) ? 1.0 : -1.0;
    int j;
    if (k == 0) return f(x);
    for (j = 2; j <= k - 1; j++) fk1 *= j;
    fk = fk1 * k;
    return -signo * fk1 / pow(x, k) + signo * fk / pow(x, k + 1);
}

/* ----------------------------------------------------------------------------
   Parametros del calculo
   ---------------------------------------------------------------------------- */
#define MAX_N      200       /* maximo de subintervalos (filas de la tabla)  */
#define N_DIR      3         /* adelante, atras, centrada                    */
#define ADELANTE   0
#define ATRAS      1
#define CENTRADA   2
#define N_HALVINGS 6         /* reducciones de h en la tabla de convergencia */
#define TOL_CERO   1e-12     /* "es cero" para comparaciones                 */

static const char *NOMBRE_DIR[N_DIR]  = { "Adelante", "Atras", "Centrada" };

/* Formulas y terminos de error en texto, [ORDEN_DERIV - 1][direccion] */
static const char *TXT_FORMULA[2][N_DIR] = {
    { "[ -f(xi+2) + 4 f(xi+1) - 3 f(xi) ] / (2h)",
      "[ 3 f(xi) - 4 f(xi-1) + f(xi-2) ] / (2h)",
      "[ -f(xi+2) + 8 f(xi+1) - 8 f(xi-1) + f(xi-2) ] / (12h)" },
    { "[ -f(xi+3) + 4 f(xi+2) - 5 f(xi+1) + 2 f(xi) ] / h^2",
      "[ 2 f(xi) - 5 f(xi-1) + 4 f(xi-2) - f(xi-3) ] / h^2",
      "[ -f(xi+2) + 16 f(xi+1) - 30 f(xi) + 16 f(xi-1) - f(xi-2) ] / (12 h^2)" }
};
static const char *TXT_ERROR[2][N_DIR] = {
    { "O(h^2): aprox = f' - f'''(xi)/3 * h^2",
      "O(h^2): aprox = f' - f'''(xi)/3 * h^2",
      "O(h^4): aprox = f' - f^(5)(xi)/30 * h^4" },
    { "O(h^2): aprox = f'' - 11/12 f''''(xi) * h^2",
      "O(h^2): aprox = f'' - 11/12 f''''(xi) * h^2",
      "O(h^4): aprox = f'' - f^(6)(xi)/90 * h^4" }
};

/* Un valor es finito si no es NaN ni infinito (portable, sin isfinite) */
int es_finito(double v)
{
    return (v == v) && (fabs(v) < 1e300);
}

/* Evita imprimir "-0.000000" cuando un valor es ruido de redondeo (solo para mostrar) */
double lim(double v)
{
    return (fabs(v) < 1e-12) ? 0.0 : v;
}

/* Igual que lim() pero con el umbral de %.6f: evita "-0.000000" cuando |valor| < 5e-7 (solo para mostrar) */
double lim6(double v)
{
    return (fabs(v) < 5e-7) ? 0.0 : v;
}

/* ----------------------------------------------------------------------------
   Aproximacion de la derivada en el punto x con paso h (las formulas)
   ---------------------------------------------------------------------------- */
double aproximar(int dir, double x, double h)
{
    if (ORDEN_DERIV == 1) {
        if (dir == ADELANTE)
            return (-f(x + 2.0 * h) + 4.0 * f(x + h) - 3.0 * f(x)) / (2.0 * h);
        if (dir == ATRAS)
            return (3.0 * f(x) - 4.0 * f(x - h) + f(x - 2.0 * h)) / (2.0 * h);
        return (-f(x + 2.0 * h) + 8.0 * f(x + h) - 8.0 * f(x - h) + f(x - 2.0 * h)) / (12.0 * h);
    }
    if (dir == ADELANTE)
        return (-f(x + 3.0 * h) + 4.0 * f(x + 2.0 * h) - 5.0 * f(x + h) + 2.0 * f(x)) / (h * h);
    if (dir == ATRAS)
        return (2.0 * f(x) - 5.0 * f(x - h) + 4.0 * f(x - 2.0 * h) - f(x - 3.0 * h)) / (h * h);
    return (-f(x + 2.0 * h) + 16.0 * f(x + h) - 30.0 * f(x) + 16.0 * f(x - h) - f(x - 2.0 * h)) / (12.0 * h * h);
}

/* Cuantos nodos hacia cada lado necesita la formula (alcance) */
int alcance(int dir)
{
    if (dir == CENTRADA) return 2;
    return (ORDEN_DERIV == 1) ? 2 : 3;
}

/* n minimo para que la formula se pueda calcular en algun nodo */
int n_minimo(int dir)
{
    if (dir == CENTRADA) return 4;
    return alcance(dir);
}

/* Se puede calcular la formula en el nodo i (0..n)? */
int valido(int dir, int i, int n)
{
    if (dir == ADELANTE) return (i + alcance(dir) <= n);
    if (dir == ATRAS)    return (i - alcance(dir) >= 0);
    return (i >= 2 && i <= n - 2);
}

/* Termino principal del error:  aprox = f^(p) + K * f^(q) * h^r   (r = orden) */
void constantes_error(int dir, int *q, int *r, double *K)
{
    if (ORDEN_DERIV == 1) {
        if (dir == ADELANTE)      { *q = 3; *r = 2; *K = -1.0 / 3.0; }
        else if (dir == ATRAS)    { *q = 3; *r = 2; *K = -1.0 / 3.0; }
        else                      { *q = 5; *r = 4; *K = -1.0 / 30.0; }
    } else {
        if (dir == ADELANTE)      { *q = 4; *r = 2; *K = -11.0 / 12.0; }
        else if (dir == ATRAS)    { *q = 4; *r = 2; *K = -11.0 / 12.0; }
        else                      { *q = 6; *r = 4; *K = -1.0 / 90.0; }
    }
}

int main(void)
{
    /* ---------------- Parametros ---------------- */
    double x0 = 1.5;         /* extremo izquierdo del intervalo          */
    double xf = 3.5;         /* extremo derecho del intervalo (x_final)  */
    int n = 4;               /* cantidad de subintervalos (h = (xf-x0)/n) */
    int i_eval = 2;          /* indice del nodo xi donde se pide la derivada (0..n) */
    /* -------------------------------------------- */

    static double d[N_DIR][MAX_N + 1];     /* aproximaciones por formula y nodo */
    static int ok[N_DIR][MAX_N + 1];       /* 1 si se pudo calcular             */
    double xs[MAX_N + 1];
    char nombre_der[8];
    int i, j, w, hh, q, r;
    double h, x, xe, hk, e, ex, Kc, t;
    double ep[N_DIR];

    /* ---------------- Validaciones ---------------- */
    if (!es_finito(x0) || !es_finito(xf)) {
        printf("[X] Los extremos del intervalo deben ser numeros finitos.\n");
        return 1;
    }
    if (x0 >= xf) {
        printf("[X] Se requiere x0 < x_final (x0 = %g, x_final = %g).\n", x0, xf);
        return 1;
    }
    if (ORDEN_DERIV < 1 || ORDEN_DERIV > 2) {
        printf("[X] ORDEN_DERIV debe ser 1 o 2 (ORDEN_DERIV = %d).\n", ORDEN_DERIV);
        return 1;
    }
    if (n < 1 || n > MAX_N) {
        printf("[X] n debe estar entre 1 y %d (n = %d).\n", MAX_N, n);
        return 1;
    }
    if (i_eval < 0 || i_eval > n) {
        printf("[X] i_eval debe estar entre 0 y n = %d (i_eval = %d).\n", n, i_eval);
        return 1;
    }

    h = (xf - x0) / n;
    for (i = 0; i <= n; i++) xs[i] = x0 + i * h;

    for (j = 0; j < N_DIR; j++) {
        if (n < n_minimo(j))
            printf("[WARNING] Con n = %d la formula \"%s\" no se puede calcular en ningun nodo (necesita n >= %d).\n",
                   n, NOMBRE_DIR[j], n_minimo(j));
        for (i = 0; i <= n; i++) {
            ok[j][i] = 0;
            d[j][i] = 0.0;
            if (!valido(j, i, n)) continue;
            d[j][i] = aproximar(j, xs[i], h);
            if (!es_finito(d[j][i])) {
                printf("[X] f no es finita cerca de x%d = %g (formula %s).\n", i, xs[i], NOMBRE_DIR[j]);
                return 1;
            }
            ok[j][i] = 1;
        }
    }
    if (!es_finito(f(xs[i_eval]))) {
        printf("[X] f no esta definida o no es finita en x%d = %g.\n", i_eval, xs[i_eval]);
        return 1;
    }

    if (ORDEN_DERIV == 1) sprintf(nombre_der, "f'");
    else                  sprintf(nombre_der, "f''");

    /* ---------------- Datos ---------------- */
    printf("==============================================================================\n");
    printf("DIFERENCIACION NUMERICA MEJORADA (diferencias finitas)\n");
    printf("==============================================================================\n");
    printf("DATOS\n");
    printf("  Funcion        : %s\n", NOMBRE_F);
    printf("  Se pide        : %s   (derivada de orden %d, formulas mejoradas)\n", nombre_der, ORDEN_DERIV);
    printf("  Intervalo      : [x0, x_final] = [%g, %g]\n", x0, xf);
    printf("  Subintervalos  : n = %d      Paso: h = (x_final - x0)/n = %g\n", n, h);
    printf("  Nodo pedido    : i = %d   (x%d = %g)\n", i_eval, i_eval, xs[i_eval]);
    printf("  Formulas       :\n");
    for (j = 0; j < N_DIR; j++)
        printf("    - %-9s: %s(xi) ~ %s\n", NOMBRE_DIR[j], nombre_der, TXT_FORMULA[ORDEN_DERIV - 1][j]);
    printf("  Error teorico  :\n");
    for (j = 0; j < N_DIR; j++)
        printf("    - %-9s: %s\n", NOMBRE_DIR[j], TXT_ERROR[ORDEN_DERIV - 1][j]);

    w = 14;
    (void)w;

#if VER_DETALLE
    /* ---------------- Tabla de valores ---------------- */
    printf("\nVALORES EN CADA NODO   (\"-\" = esa formula no se puede calcular en ese nodo)\n");
    printf("  %3s | %10s | %12s", "i", "xi", "f(xi)");
    for (j = 0; j < N_DIR; j++) printf(" | %*s", w, NOMBRE_DIR[j]);
#if USAR_DERIV
    printf(" | %*s", w, "exacta");
#endif
    printf("\n");
    printf("  ----------------------------------------------------------------------------------\n");
    for (i = 0; i <= n; i++) {
        printf("  %3d | %10.6f | %12.6f", i, lim(xs[i]), lim6(f(xs[i])));
        for (j = 0; j < N_DIR; j++) {
            if (ok[j][i]) printf(" | %*.6f", w, lim6(d[j][i]));
            else          printf(" | %*s", w, "-");
        }
#if USAR_DERIV
        ex = fder(ORDEN_DERIV, xs[i]);
        if (es_finito(ex)) printf(" | %*.6f", w, lim6(ex));
        else               printf(" | %*s", w, "n/d");
#endif
        printf("%s\n", (i == i_eval) ? "   <- pedido" : "");
    }
#endif

    /* ---------------- Resultado ---------------- */
    printf("\n==============================================================================\n");
    printf("RESULTADO EN x%d = %g\n", i_eval, xs[i_eval]);
    printf("==============================================================================\n");
    for (j = 0; j < N_DIR; j++) {
        printf("  %-9s: ", NOMBRE_DIR[j]);
        if (ok[j][i_eval])
            printf("%s(%g) ~ %.6f\n", nombre_der, xs[i_eval], lim6(d[j][i_eval]));
        else
            printf("[WARNING] no se puede calcular en el nodo i = %d con esta formula.\n", i_eval);
    }

    /* ---------------- Error ---------------- */
    printf("\n==============================================================================\n");
    printf("ERROR\n");
    printf("==============================================================================\n");
#if USAR_DERIV
#if VER_DETALLE
    printf("Error en cada nodo:  e = exacta - aprox   (e > 0 subestima, e < 0 sobreestima)\n");
    printf("  %3s | %10s", "i", "xi");
    for (j = 0; j < N_DIR; j++) printf(" | %*s", w, NOMBRE_DIR[j]);
    printf("\n");
    printf("  ----------------------------------------------------------------------------------\n");
    for (i = 0; i <= n; i++) {
        printf("  %3d | %10.6f", i, lim(xs[i]));
        ex = fder(ORDEN_DERIV, xs[i]);
        for (j = 0; j < N_DIR; j++) {
            if (ok[j][i] && es_finito(ex)) printf(" | %*.6f", w, lim6(ex - d[j][i]));
            else                           printf(" | %*s", w, "-");
        }
        printf("%s\n", (i == i_eval) ? "   <- pedido" : "");
    }
#endif
    printf("\nEn el nodo pedido (x%d = %g), error exacto contra teorico (Taylor):\n", i_eval, xs[i_eval]);
    printf("  %-9s | %12s | %12s | %12s | %s\n", "Formula", "e exacto", "e teorico", "|e| porc.", "Interpretacion");
    printf("  ------------------------------------------------------------------------------\n");
    ex = fder(ORDEN_DERIV, xs[i_eval]);
    for (j = 0; j < N_DIR; j++) {
        if (!ok[j][i_eval] || !es_finito(ex)) {
            printf("  %-9s | %12s | %12s | %12s | n/d\n", NOMBRE_DIR[j], "-", "-", "-");
            continue;
        }
        e = ex - d[j][i_eval];
        printf("  %-9s | %+12.6f | ", NOMBRE_DIR[j], lim6(e));
        constantes_error(j, &q, &r, &Kc);
        t = fder(q, xs[i_eval]);
        if (es_finito(t))
            printf("%+12.6f | ", lim6(-Kc * t * pow(h, r)));
        else
            printf("%12s | ", "n/d");
        if (fabs(ex) > TOL_CERO)
            printf("%11.4f%% | ", fabs(e) / fabs(ex) * 100.0);
        else
            printf("%12s | ", "n/d");
        printf("%s\n", (fabs(e) < 1e-9) ? "exacto" : (e > 0) ? "subestima" : "sobreestima");
    }
    printf("  (El error teorico usa solo el primer termino de Taylor: e ~ -K * f^(q) * h^r.)\n");

#if VER_DETALLE
    /* ---------------- Convergencia ---------------- */
    printf("\n==============================================================================\n");
    printf("CONVERGENCIA EN x%d = %g   (se divide h a la mitad en cada fila)\n", i_eval, xs[i_eval]);
    printf("==============================================================================\n");
    printf("  Cociente = |e(h)| / |e(h/2)| ~ 2^r  si el error es O(h^r): 2 -> O(h), 4 -> O(h^2), 16 -> O(h^4).\n");
    printf("  %12s", "h");
    for (j = 0; j < N_DIR; j++) printf(" | %-15s %5s", NOMBRE_DIR[j], "coc.");
    printf("\n");
    printf("  ------------------------------------------------------------------------------------\n");
    xe = xs[i_eval];
    hk = h;
    for (j = 0; j < N_DIR; j++) ep[j] = -1.0;
    for (hh = 0; hh <= N_HALVINGS; hh++) {
        printf("  %12.6f", hk);
        for (j = 0; j < N_DIR; j++) {
            if (!ok[j][i_eval] || !es_finito(ex)) {
                printf(" | %15s %5s", "-", "-");
                continue;
            }
            x = aproximar(j, xe, hk);
            if (!es_finito(x)) {
                printf(" | %15s %5s", "n/d", "-");
                ep[j] = -1.0;
                continue;
            }
            e = fabs(ex - x);
            if (ep[j] > TOL_CERO && e > TOL_CERO)
                printf(" | %15.10f %5.2f", e, ep[j] / e);
            else
                printf(" | %15.10f %5s", e, "-");
            ep[j] = e;
        }
        printf("\n");
        hk /= 2.0;
    }
    printf("  (Con h muy chico, el error de redondeo puede arruinar el cociente.)\n");
#else
    (void)xe; (void)hk; (void)hh; (void)ep; (void)x;
#endif
#else
    printf("Error: no disponible (USAR_DERIV = 0, no se definio fder).\n");
    (void)xe; (void)hk; (void)e; (void)ep; (void)hh; (void)x; (void)ex; (void)Kc; (void)q; (void)r; (void)t;
#endif

    return 0;
}