#include <stdio.h>
#include <math.h>

/* ============================================================================
   DIFERENCIACION NUMERICA DE ORDEN SUPERIOR  (tercera y cuarta derivada)

   Se aproxima f'''(x) o f''''(x) con valores de f en nodos equiespaciados:
         h = (x_final - x0) / n          xi = x0 + i*h        i = 0, ..., n

   Se calculan las 3 direcciones y se elige la version de las formulas:
         VERSION 1 = formulas basicas      VERSION 2 = formulas mejoradas

   TERCERA DERIVADA f'''(xi)                                         error (aprox = f''' + T)
   v1 ADELANTE : [ f(xi+3) - 3 f(xi+2) + 3 f(xi+1) - f(xi) ] / h^3    T = + 3/2 f''''(xi) * h     O(h)
   v1 ATRAS    : [ f(xi) - 3 f(xi-1) + 3 f(xi-2) - f(xi-3) ] / h^3    T = - 3/2 f''''(xi) * h     O(h)
   v1 CENTRADA : [ f(xi+2) - 2 f(xi+1) + 2 f(xi-1) - f(xi-2) ] / (2h^3)
                                                                      T = + 1/4 f^(5)(xi) * h^2   O(h^2)
   v2 ADELANTE : [ -3 f(xi+4) + 14 f(xi+3) - 24 f(xi+2) + 18 f(xi+1) - 5 f(xi) ] / (2h^3)
                                                                      T = - 7/4 f^(5)(xi) * h^2   O(h^2)
   v2 ATRAS    : [ 5 f(xi) - 18 f(xi-1) + 24 f(xi-2) - 14 f(xi-3) + 3 f(xi-4) ] / (2h^3)
                                                                      T = - 7/4 f^(5)(xi) * h^2   O(h^2)
   v2 CENTRADA : [ -f(xi+3) + 8 f(xi+2) - 13 f(xi+1) + 13 f(xi-1) - 8 f(xi-2) + f(xi-3) ] / (8h^3)
                                                                      T = - 7/120 f^(7)(xi) * h^4 O(h^4)

   CUARTA DERIVADA f''''(xi)                                         error (aprox = f'''' + T)
   v1 ADELANTE : [ f(xi+4) - 4 f(xi+3) + 6 f(xi+2) - 4 f(xi+1) + f(xi) ] / h^4
                                                                      T = + 2 f^(5)(xi) * h       O(h)
   v1 ATRAS    : [ f(xi) - 4 f(xi-1) + 6 f(xi-2) - 4 f(xi-3) + f(xi-4) ] / h^4
                                                                      T = - 2 f^(5)(xi) * h       O(h)
   v1 CENTRADA : [ f(xi+2) - 4 f(xi+1) + 6 f(xi) - 4 f(xi-1) + f(xi-2) ] / h^4
                                                                      T = + 1/6 f^(6)(xi) * h^2   O(h^2)
   v2 ADELANTE : [ -2 f(xi+5) + 11 f(xi+4) - 24 f(xi+3) + 26 f(xi+2) - 14 f(xi+1) + 3 f(xi) ] / h^4
                                                                      T = - 17/6 f^(6)(xi) * h^2  O(h^2)
   v2 ATRAS    : [ 3 f(xi) - 14 f(xi-1) + 26 f(xi-2) - 24 f(xi-3) + 11 f(xi-4) - 2 f(xi-5) ] / h^4
                                                                      T = - 17/6 f^(6)(xi) * h^2  O(h^2)
   v2 CENTRADA : [ -f(xi+3) + 12 f(xi+2) - 39 f(xi+1) + 56 f(xi) - 39 f(xi-1) + 12 f(xi-2) - f(xi-3) ] / (6h^4)
                                                                      T = - 7/240 f^(8)(xi) * h^4 O(h^4)

   Nodos donde se puede calcular (la formula usa f(xi+a) ... f(xi+b)): hace falta
   i+a >= 0 e i+b <= n.  El programa muestra "-" donde no se puede y avisa el n minimo.

   Error:  e = exacta - aprox = -T        (e > 0 subestima, e < 0 sobreestima)
   El error teorico usa solo el primer termino de Taylor (sirve cuando h es chico).
   Si se divide h por 2:  O(h) -> /2;  O(h^2) -> /4;  O(h^4) -> /16.

   Salida: por defecto solo DATOS, RESULTADO y el ERROR en el nodo pedido.
   Con VER_DETALLE 1 se agregan las tablas por nodo y la de convergencia.

   Es un metodo DIRECTO (no iterativo): no tiene tol ni max_iter.

   Compilar (ZinjaI usa gcc): gcc diferenciacion_orden_superior.c -o diferenciacion_orden_superior -lm
   ============================================================================ */

/* ============================================================================
   QUE CALCULAR  (cambiar este numero)
   ============================================================================ */
#define ORDEN_DERIV 3     /* 3 = f''' (tercera derivada),  4 = f'''' (cuarta derivada) */
#define VERSION     1     /* 1 = formulas basicas,  2 = formulas mejoradas             */
#define VER_DETALLE 0     /* 0 = solo resultado y error en el nodo pedido;  1 = agrega tablas por nodo y convergencia */

/* ============================================================================
   FUNCION DEL EJERCICIO  (cambiar f y, si se quiere, sus derivadas, juntas)

   Ejemplo (el que esta activo):  f(x) = ln(x) + 1/x
       x0 = 1, x_final = 6, n = 10 (h = 0.5), nodo i = 5 (x = 3.5)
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

/* Formulas de diferencias:  derivada ~ ( sum c[k] * f(xi + (ini+k) h) ) / (den * h^ORDEN_DERIV) */
#define MAX_COEF 7
typedef struct {
    int ini;                 /* primer desplazamiento (en pasos h)        */
    int nc;                  /* cantidad de coeficientes                  */
    double c[MAX_COEF];      /* coeficientes de f(xi+ini), f(xi+ini+1)... */
    double den;              /* divisor numerico (el h^k se aplica aparte) */
    int q, r;                /* error: aprox = f^(p) + K f^(q) h^r        */
    double K;
} Formula;

/* FORM[ORDEN_DERIV - 3][VERSION - 1][direccion] */
static const Formula FORM[2][2][N_DIR] = {
  { /* f''' */
    { /* v1 */
      { 0, 4, { -1, 3, -3, 1 },                 1.0, 4, 1,  3.0 / 2.0 },
      { -3, 4, { -1, 3, -3, 1 },                1.0, 4, 1, -3.0 / 2.0 },
      { -2, 5, { -1, 2, 0, -2, 1 },             2.0, 5, 2,  1.0 / 4.0 }
    },
    { /* v2 */
      { 0, 5, { -5, 18, -24, 14, -3 },          2.0, 5, 2, -7.0 / 4.0 },
      { -4, 5, { 3, -14, 24, -18, 5 },          2.0, 5, 2, -7.0 / 4.0 },
      { -3, 7, { 1, -8, 13, 0, -13, 8, -1 },    8.0, 7, 4, -7.0 / 120.0 }
    }
  },
  { /* f'''' */
    { /* v1 */
      { 0, 5, { 1, -4, 6, -4, 1 },              1.0, 5, 1,  2.0 },
      { -4, 5, { 1, -4, 6, -4, 1 },             1.0, 5, 1, -2.0 },
      { -2, 5, { 1, -4, 6, -4, 1 },             1.0, 6, 2,  1.0 / 6.0 }
    },
    { /* v2 */
      { 0, 6, { 3, -14, 26, -24, 11, -2 },      1.0, 6, 2, -17.0 / 6.0 },
      { -5, 6, { -2, 11, -24, 26, -14, 3 },     1.0, 6, 2, -17.0 / 6.0 },
      { -3, 7, { -1, 12, -39, 56, -39, 12, -1 }, 6.0, 8, 4, -7.0 / 240.0 }
    }
  }
};

/* Formulas y terminos de error en texto, [ORDEN_DERIV - 3][VERSION - 1][direccion] */
static const char *TXT_FORMULA[2][2][N_DIR] = {
  { { "[ f(xi+3) - 3 f(xi+2) + 3 f(xi+1) - f(xi) ] / h^3",
      "[ f(xi) - 3 f(xi-1) + 3 f(xi-2) - f(xi-3) ] / h^3",
      "[ f(xi+2) - 2 f(xi+1) + 2 f(xi-1) - f(xi-2) ] / (2h^3)" },
    { "[ -3 f(xi+4) + 14 f(xi+3) - 24 f(xi+2) + 18 f(xi+1) - 5 f(xi) ] / (2h^3)",
      "[ 5 f(xi) - 18 f(xi-1) + 24 f(xi-2) - 14 f(xi-3) + 3 f(xi-4) ] / (2h^3)",
      "[ -f(xi+3) + 8 f(xi+2) - 13 f(xi+1) + 13 f(xi-1) - 8 f(xi-2) + f(xi-3) ] / (8h^3)" } },
  { { "[ f(xi+4) - 4 f(xi+3) + 6 f(xi+2) - 4 f(xi+1) + f(xi) ] / h^4",
      "[ f(xi) - 4 f(xi-1) + 6 f(xi-2) - 4 f(xi-3) + f(xi-4) ] / h^4",
      "[ f(xi+2) - 4 f(xi+1) + 6 f(xi) - 4 f(xi-1) + f(xi-2) ] / h^4" },
    { "[ -2 f(xi+5) + 11 f(xi+4) - 24 f(xi+3) + 26 f(xi+2) - 14 f(xi+1) + 3 f(xi) ] / h^4",
      "[ 3 f(xi) - 14 f(xi-1) + 26 f(xi-2) - 24 f(xi-3) + 11 f(xi-4) - 2 f(xi-5) ] / h^4",
      "[ -f(xi+3) + 12 f(xi+2) - 39 f(xi+1) + 56 f(xi) - 39 f(xi-1) + 12 f(xi-2) - f(xi-3) ] / (6h^4)" } }
};
static const char *TXT_ERROR[2][2][N_DIR] = {
  { { "O(h):   aprox = f''' + 3/2 f''''(xi) * h",
      "O(h):   aprox = f''' - 3/2 f''''(xi) * h",
      "O(h^2): aprox = f''' + 1/4 f^(5)(xi) * h^2" },
    { "O(h^2): aprox = f''' - 7/4 f^(5)(xi) * h^2",
      "O(h^2): aprox = f''' - 7/4 f^(5)(xi) * h^2",
      "O(h^4): aprox = f''' - 7/120 f^(7)(xi) * h^4" } },
  { { "O(h):   aprox = f'''' + 2 f^(5)(xi) * h",
      "O(h):   aprox = f'''' - 2 f^(5)(xi) * h",
      "O(h^2): aprox = f'''' + 1/6 f^(6)(xi) * h^2" },
    { "O(h^2): aprox = f'''' - 17/6 f^(6)(xi) * h^2",
      "O(h^2): aprox = f'''' - 17/6 f^(6)(xi) * h^2",
      "O(h^4): aprox = f'''' - 7/240 f^(8)(xi) * h^4" } }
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
    const Formula *F = &FORM[ORDEN_DERIV - 3][VERSION - 1][dir];
    double suma = 0.0, hp = 1.0;
    int k;
    for (k = 0; k < F->nc; k++)
        if (F->c[k] != 0.0) suma += F->c[k] * f(x + (F->ini + k) * h);
    for (k = 0; k < ORDEN_DERIV; k++) hp *= h;
    return suma / (F->den * hp);
}

/* n minimo para que la formula se pueda calcular en algun nodo */
int n_minimo(int dir)
{
    return FORM[ORDEN_DERIV - 3][VERSION - 1][dir].nc - 1;
}

/* Se puede calcular la formula en el nodo i (0..n)? */
int valido(int dir, int i, int n)
{
    const Formula *F = &FORM[ORDEN_DERIV - 3][VERSION - 1][dir];
    return (i + F->ini >= 0 && i + F->ini + F->nc - 1 <= n);
}

/* Termino principal del error:  aprox = f^(p) + K * f^(q) * h^r   (r = orden) */
void constantes_error(int dir, int *q, int *r, double *K)
{
    const Formula *F = &FORM[ORDEN_DERIV - 3][VERSION - 1][dir];
    *q = F->q; *r = F->r; *K = F->K;
}

int main(void)
{
    /* ---------------- Parametros ---------------- */
    double x0 = 1.0;         /* extremo izquierdo del intervalo          */
    double xf = 6.0;         /* extremo derecho del intervalo (x_final)  */
    int n = 10;              /* cantidad de subintervalos (h = (xf-x0)/n) */
    int i_eval = 5;          /* indice del nodo xi donde se pide la derivada (0..n) */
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
    if (ORDEN_DERIV < 3 || ORDEN_DERIV > 4) {
        printf("[X] ORDEN_DERIV debe ser 3 o 4 (ORDEN_DERIV = %d).\n", ORDEN_DERIV);
        return 1;
    }
    if (VERSION < 1 || VERSION > 2) {
        printf("[X] VERSION debe ser 1 (basicas) o 2 (mejoradas) (VERSION = %d).\n", VERSION);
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

    if (ORDEN_DERIV == 3) sprintf(nombre_der, "f'''");
    else                  sprintf(nombre_der, "f''''");

    /* ---------------- Datos ---------------- */
    printf("==============================================================================\n");
    printf("DIFERENCIACION NUMERICA DE ORDEN SUPERIOR (diferencias finitas)\n");
    printf("==============================================================================\n");
    printf("DATOS\n");
    printf("  Funcion        : %s\n", NOMBRE_F);
    printf("  Se pide        : %s   (derivada de orden %d, formulas %s)\n", nombre_der, ORDEN_DERIV,
           (VERSION == 1) ? "basicas" : "mejoradas");
    printf("  Intervalo      : [x0, x_final] = [%g, %g]\n", x0, xf);
    printf("  Subintervalos  : n = %d      Paso: h = (x_final - x0)/n = %g\n", n, h);
    printf("  Nodo pedido    : i = %d   (x%d = %g)\n", i_eval, i_eval, xs[i_eval]);
    printf("  Formulas       :\n");
    for (j = 0; j < N_DIR; j++)
        printf("    - %-9s: %s(xi) ~ %s\n", NOMBRE_DIR[j], nombre_der, TXT_FORMULA[ORDEN_DERIV - 3][VERSION - 1][j]);
    printf("  Error teorico  :\n");
    for (j = 0; j < N_DIR; j++)
        printf("    - %-9s: %s\n", NOMBRE_DIR[j], TXT_ERROR[ORDEN_DERIV - 3][VERSION - 1][j]);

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