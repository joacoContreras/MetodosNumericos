#include <stdio.h>
#include <math.h>

/* ============================================================================
   DIFERENCIACION NUMERICA (diferencias finitas)

   Se aproxima f'(x), f''(x), f'''(x) o f''''(x) con valores de f en nodos
   equiespaciados:
         h = (x_final - x0) / n          xi = x0 + i*h        i = 0, ..., n

   Hay 3 direcciones y 2 versiones por cada derivada (PDF "Formulas de
   Diferenciacion"; la version 2 usa mas terminos de Taylor y es mas exacta):

     ADELANTE : usa xi, xi+1, xi+2, ...    se puede calcular hasta el nodo n-m
     ATRAS    : usa xi, xi-1, xi-2, ...    se puede calcular desde el nodo m
     CENTRADA : usa xi-m ... xi+m          se puede calcular de m a n-m
                (m = alcance de la formula hacia cada lado)

   Ejemplos (primera derivada):
     adelante v1  [ f(xi+1) - f(xi) ] / h                              O(h)
     adelante v2  [ -f(xi+2) + 4 f(xi+1) - 3 f(xi) ] / (2h)            O(h^2)
     atras    v1  [ f(xi) - f(xi-1) ] / h                              O(h)
     atras    v2  [ 3 f(xi) - 4 f(xi-1) + f(xi-2) ] / (2h)             O(h^2)
     centrada v1  [ f(xi+1) - f(xi-1) ] / (2h)                         O(h^2)
     centrada v2  [ -f(xi+2) + 8 f(xi+1) - 8 f(xi-1) + f(xi-2) ] / (12h)   O(h^4)

   El orden del error y su constante NO se cargan a mano: el programa los calcula
   con Taylor a partir de los coeficientes (momentos de la formula) y a la vez
   verifica que la formula sea correcta (bloque VERIFICACION DE LA FORMULA).
       aprox = f^(p) + K * f^(q) * h^r     ->   e = exacta - aprox = -K * f^(q) * h^r

   Errata: en el algoritmo del apunte la centrada dice f(xi+h) - f(xi) (debe ser
   f(xi+h) - f(xi-h)) y la de atras dice f(xi) + f(xi-h) (debe ser f(xi) - f(xi-h)).

   Es un metodo DIRECTO (no iterativo): no tiene tol ni max_iter.

   Compilar (ZinjaI usa gcc): gcc diferenciacion_numerica.c -o diferenciacion_numerica -lm
   ============================================================================ */

/* ============================================================================
   QUE CALCULAR  (cambiar estos tres numeros)
   ============================================================================ */
#define ORDEN_DERIV 1     /* 1 = f',  2 = f'',  3 = f''',  4 = f''''                    */
#define DIRECCION   0     /* 0 = las 3 direcciones, 1 = adelante, 2 = atras, 3 = centrada */
#define VERSION     1     /* 1 = version simple, 2 = version mas exacta,
                             0 = ambas (solo si DIRECCION es 1, 2 o 3)                  */

/* ============================================================================
   FUNCION DEL EJERCICIO  (cambiar f, y si se quiere sus derivadas, juntas)

   Ejemplo del apunte (el que esta activo):  f(x) = ln(x) + 1/x
       x0 = 1.5, x_final = 2.5, n = 2  (h = 0.5);  f'(1.5) adelante = 0.24, exacta 0.22
   ============================================================================ */
#define NOMBRE_F "f(x) = ln(x) + 1/x"

double f(double x)
{
    return log(x) + 1.0 / x;
}

/* Opcional: derivada k-esima exacta de f, fder(k, x), para calcular el error
   exacto y el teorico. Hace falta hasta k = ORDEN_DERIV para el error exacto, y
   hasta k = ORDEN_DERIV + 4 para el teorico (si no se conoce una k, devolver
   NAN o 1e308*10 y ese dato se muestra como n/d).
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
#define N_FORM     24        /* 4 derivadas x 3 direcciones x 2 versiones    */
#define N_HALVINGS 6         /* reducciones de h en la tabla de convergencia */
#define TOL_CERO   1e-12     /* "es cero" para comparaciones                 */
#define TOL_MOM    1e-9      /* tolerancia al verificar los coeficientes     */

/* ----------------------------------------------------------------------------
   Formulas del PDF: derivada p, direccion (0 adelante, 1 atras, 2 centrada),
   version, terminos (desplazamiento j de xi+j*h y coeficiente) y denominador
   (la formula es  suma de coef*f(xi+j*h) / (den * h^p) ).
   ---------------------------------------------------------------------------- */
typedef struct {
    int p, dir, ver, nt;
    int off[7];
    double coef[7];
    double den;
} Formula;

static const Formula FORM[N_FORM] = {
    /* ---- primera derivada ---- */
    { 1, 0, 1, 2, { 0, 1 },                { -1, 1 },                         1 },
    { 1, 0, 2, 3, { 0, 1, 2 },             { -3, 4, -1 },                     2 },
    { 1, 1, 1, 2, { 0, -1 },               { 1, -1 },                         1 },
    { 1, 1, 2, 3, { 0, -1, -2 },           { 3, -4, 1 },                      2 },
    { 1, 2, 1, 2, { 1, -1 },               { 1, -1 },                         2 },
    { 1, 2, 2, 4, { 2, 1, -1, -2 },        { -1, 8, -8, 1 },                  12 },
    /* ---- segunda derivada ---- */
    { 2, 0, 1, 3, { 0, 1, 2 },             { 1, -2, 1 },                      1 },
    { 2, 0, 2, 4, { 0, 1, 2, 3 },          { 2, -5, 4, -1 },                  1 },
    { 2, 1, 1, 3, { 0, -1, -2 },           { 1, -2, 1 },                      1 },
    { 2, 1, 2, 4, { 0, -1, -2, -3 },       { 2, -5, 4, -1 },                  1 },
    { 2, 2, 1, 3, { 1, 0, -1 },            { 1, -2, 1 },                      1 },
    { 2, 2, 2, 5, { 2, 1, 0, -1, -2 },     { -1, 16, -30, 16, -1 },           12 },
    /* ---- tercera derivada ---- */
    { 3, 0, 1, 4, { 0, 1, 2, 3 },          { -1, 3, -3, 1 },                  1 },
    { 3, 0, 2, 5, { 0, 1, 2, 3, 4 },       { -5, 18, -24, 14, -3 },           2 },
    { 3, 1, 1, 4, { 0, -1, -2, -3 },       { 1, -3, 3, -1 },                  1 },
    { 3, 1, 2, 5, { 0, -1, -2, -3, -4 },   { 5, -18, 24, -14, 3 },            2 },
    { 3, 2, 1, 4, { 2, 1, -1, -2 },        { 1, -2, 2, -1 },                  2 },
    { 3, 2, 2, 6, { 3, 2, 1, -1, -2, -3 }, { -1, 8, -13, 13, -8, 1 },         8 },
    /* ---- cuarta derivada ---- */
    { 4, 0, 1, 5, { 0, 1, 2, 3, 4 },       { 1, -4, 6, -4, 1 },               1 },
    { 4, 0, 2, 6, { 0, 1, 2, 3, 4, 5 },    { 3, -14, 26, -24, 11, -2 },       1 },
    { 4, 1, 1, 5, { 0, -1, -2, -3, -4 },   { 1, -4, 6, -4, 1 },               1 },
    { 4, 1, 2, 6, { 0, -1, -2, -3, -4, -5 }, { 3, -14, 26, -24, 11, -2 },     1 },
    { 4, 2, 1, 5, { 2, 1, 0, -1, -2 },     { 1, -4, 6, -4, 1 },               1 },
    { 4, 2, 2, 7, { 3, 2, 1, 0, -1, -2, -3 }, { -1, 12, -39, 56, -39, 12, -1 }, 6 }
};

static const char *NOMBRE_DIR[3] = { "Adelante", "Atras", "Centrada" };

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

double factorial(int k)
{
    double r = 1.0;
    int i;
    for (i = 2; i <= k; i++) r *= i;
    return r;
}

/* Momento k de la formula:  suma de coef * off^k  (0^0 = 1) */
double momento(const Formula *fm, int k)
{
    double s = 0.0;
    int j;
    for (j = 0; j < fm->nt; j++)
        s += fm->coef[j] * ((k == 0) ? 1.0 : pow((double)fm->off[j], k));
    return s;
}

/* Alcance de la formula: desplazamiento minimo y maximo */
void alcance(const Formula *fm, int *omin, int *omax)
{
    int j;
    *omin = *omax = fm->off[0];
    for (j = 1; j < fm->nt; j++) {
        if (fm->off[j] < *omin) *omin = fm->off[j];
        if (fm->off[j] > *omax) *omax = fm->off[j];
    }
}

/* Se puede calcular la formula en el nodo i (0..n)? */
int valido(const Formula *fm, int i, int n)
{
    int omin, omax;
    alcance(fm, &omin, &omax);
    return (i + omin >= 0) && (i + omax <= n);
}

/* Aproximacion de la formula en el punto x con paso h */
double aproximar(const Formula *fm, double x, double h)
{
    double s = 0.0;
    int j;
    for (j = 0; j < fm->nt; j++)
        s += fm->coef[j] * f(x + fm->off[j] * h);
    return s / (fm->den * pow(h, fm->p));
}

/* Primer momento no nulo despues de p: da el orden r, la derivada q y la
   constante K del error  aprox = f^(p) + K f^(q) h^r  (e = -K f^(q) h^r).
   Devuelve 0 si no se encuentra (formula mal cargada). */
int termino_error(const Formula *fm, int *q, int *r, double *K)
{
    int k;
    double m;
    for (k = fm->p + 1; k <= fm->p + 8; k++) {
        m = momento(fm, k);
        if (fabs(m) > TOL_MOM) {
            *q = k;
            *r = k - fm->p;
            *K = m / (fm->den * factorial(k));
            return 1;
        }
    }
    return 0;
}

/* Etiqueta tipo "Adelante v1" */
void etiqueta(const Formula *fm, char *buf)
{
    sprintf(buf, "%s v%d", NOMBRE_DIR[fm->dir], fm->ver);
}

/* Imprime una celda numerica de ancho w, o "-" si no se puede calcular */
void celda(int ok, double v, int w)
{
    if (ok) printf(" | %*.6f", w, lim6(v));
    else    printf(" | %*s", w, "-");
}

/* Imprime la formula en texto, p.ej.  [ -1*f(xi+0) + 1*f(xi+1) ] / (1 h^1) */
void imprimir_formula(const Formula *fm)
{
    int j;
    printf("[ ");
    for (j = 0; j < fm->nt; j++) {
        if (j > 0) printf(" %c ", (fm->coef[j] < 0) ? '-' : '+');
        else if (fm->coef[j] < 0) printf("-");
        if (fabs(fm->coef[j]) != 1.0) printf("%g*", fabs(fm->coef[j]));
        if (fm->off[j] == 0) printf("f(xi)");
        else printf("f(xi%+d)", fm->off[j]);
    }
    printf(" ] / ");
    if (fm->den != 1.0) printf("(%g*", fm->den); else if (fm->p > 1) printf("(");
    if (fm->p == 1) printf("h"); else printf("h^%d", fm->p);
    if (fm->den != 1.0 || fm->p > 1) printf(")");
}

int main(void)
{
    /* ---------------- Parametros ---------------- */
    double x0 = 1.5;         /* extremo izquierdo del intervalo          */
    double xf = 2.5;         /* extremo derecho del intervalo (x_final)  */
    int n = 2;               /* cantidad de subintervalos (h = (xf-x0)/n) */
    int i_eval = 0;          /* indice del nodo xi donde se pide la derivada (0..n) */
    /* -------------------------------------------- */

    static double d[3][MAX_N + 1];         /* aproximaciones por formula y nodo */
    static int ok[3][MAX_N + 1];           /* 1 si se pudo calcular             */
    double xs[MAX_N + 1];
    const Formula *sel[3];
    int nsel = 0;
    char et[32], nombre_der[8];
    int idx, i, j, k, w, hh, omin, omax;
    int q, r, tiene_t, mom_ok, todo_ok;
    double h, x, xe, hk, e, m, esperado, fi, ex, Kc;
    double ep[3];

    /* ---------------- Validaciones ---------------- */
    if (!es_finito(x0) || !es_finito(xf)) {
        printf("[X] Los extremos del intervalo deben ser numeros finitos.\n");
        return 1;
    }
    if (x0 >= xf) {
        printf("[X] Se requiere x0 < x_final (x0 = %g, x_final = %g).\n", x0, xf);
        return 1;
    }
    if (ORDEN_DERIV < 1 || ORDEN_DERIV > 4) {
        printf("[X] ORDEN_DERIV debe estar entre 1 y 4 (ORDEN_DERIV = %d).\n", ORDEN_DERIV);
        return 1;
    }
    if (DIRECCION < 0 || DIRECCION > 3) {
        printf("[X] DIRECCION debe estar entre 0 y 3 (DIRECCION = %d).\n", DIRECCION);
        return 1;
    }
    if (VERSION < 0 || VERSION > 2) {
        printf("[X] VERSION debe ser 0, 1 o 2 (VERSION = %d).\n", VERSION);
        return 1;
    }
    if (DIRECCION == 0 && VERSION == 0) {
        printf("[X] DIRECCION = 0 (las 3 direcciones) no se combina con VERSION = 0 (ambas versiones):\n");
        printf("    elegir una direccion, o elegir la version 1 o 2.\n");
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

    /* Seleccion de formulas segun ORDEN_DERIV, DIRECCION y VERSION */
    for (idx = 0; idx < N_FORM; idx++) {
        if (FORM[idx].p != ORDEN_DERIV) continue;
        if (DIRECCION != 0 && FORM[idx].dir != DIRECCION - 1) continue;
        if (VERSION != 0 && FORM[idx].ver != VERSION) continue;
        sel[nsel++] = &FORM[idx];
    }

    h = (xf - x0) / n;
    for (i = 0; i <= n; i++) xs[i] = x0 + i * h;

    for (j = 0; j < nsel; j++) {
        etiqueta(sel[j], et);
        alcance(sel[j], &omin, &omax);
        if (n < omax - omin)
            printf("[WARNING] Con n = %d la formula \"%s\" necesita al menos n = %d: no se puede calcular en ningun nodo.\n",
                   n, et, omax - omin);
        for (i = 0; i <= n; i++) {
            ok[j][i] = 0;
            d[j][i] = 0.0;
            if (!valido(sel[j], i, n)) continue;
            d[j][i] = aproximar(sel[j], xs[i], h);
            if (!es_finito(d[j][i])) {
                printf("[X] f no es finita cerca de x%d = %g (formula %s).\n", i, xs[i], et);
                return 1;
            }
            ok[j][i] = 1;
        }
    }
    fi = f(xs[i_eval]);
    if (!es_finito(fi)) {
        printf("[X] f no esta definida o no es finita en x%d = %g: f = %g.\n", i_eval, xs[i_eval], fi);
        return 1;
    }

    if (ORDEN_DERIV == 1) sprintf(nombre_der, "f'");
    else if (ORDEN_DERIV == 2) sprintf(nombre_der, "f''");
    else if (ORDEN_DERIV == 3) sprintf(nombre_der, "f'''");
    else sprintf(nombre_der, "f''''");

    /* ---------------- Datos ---------------- */
    printf("==============================================================================\n");
    printf("DIFERENCIACION NUMERICA (diferencias finitas)\n");
    printf("==============================================================================\n");
    printf("DATOS\n");
    printf("  Funcion        : %s\n", NOMBRE_F);
    printf("  Se pide        : %s   (derivada de orden %d)\n", nombre_der, ORDEN_DERIV);
    printf("  Intervalo      : [x0, x_final] = [%g, %g]\n", x0, xf);
    printf("  Subintervalos  : n = %d      Paso: h = (x_final - x0)/n = %g\n", n, h);
    printf("  Nodo pedido    : i = %d   (x%d = %g)\n", i_eval, i_eval, xs[i_eval]);
    printf("  Formulas       :\n");
    for (j = 0; j < nsel; j++) {
        etiqueta(sel[j], et);
        printf("    - %-11s: %s(xi) ~ ", et, nombre_der);
        imprimir_formula(sel[j]);
        tiene_t = termino_error(sel[j], &q, &r, &Kc);
        if (tiene_t) { if (r == 1) printf("     [error O(h)]\n"); else printf("     [error O(h^%d)]\n", r); }
        else printf("\n");
    }

    /* ---------------- Verificacion de las formulas ---------------- */
    printf("\nVERIFICACION DE LAS FORMULAS (momentos de Taylor)\n");
    printf("  Una formula para la derivada p es correcta si  suma(coef*j^k) = 0 para k < p\n");
    printf("  y  suma(coef*j^p) = den * p!  (asi se anulan los terminos y queda f^(p)).\n");
    todo_ok = 1;
    for (j = 0; j < nsel; j++) {
        etiqueta(sel[j], et);
        mom_ok = 1;
        for (k = 0; k < sel[j]->p; k++)
            if (fabs(momento(sel[j], k)) > TOL_MOM) mom_ok = 0;
        esperado = sel[j]->den * factorial(sel[j]->p);
        m = momento(sel[j], sel[j]->p);
        if (fabs(m - esperado) > TOL_MOM) mom_ok = 0;
        if (!mom_ok) todo_ok = 0;
        printf("  %-11s: momento k=%d = %g (esperado %g)   %s\n", et, sel[j]->p, m, esperado,
               mom_ok ? "[OK]" : "[X]");
    }
    if (!todo_ok)
        printf("  [WARNING] Alguna formula no pasa la verificacion: revisar los coeficientes cargados.\n");

    /* ---------------- Tabla de valores ---------------- */
    w = 14;
    printf("\nVALORES EN CADA NODO   (\"-\" = esa formula no se puede calcular en ese nodo)\n");
    printf("  %3s | %10s | %12s", "i", "xi", "f(xi)");
    for (j = 0; j < nsel; j++) { etiqueta(sel[j], et); printf(" | %*s", w, et); }
#if USAR_DERIV
    printf(" | %*s", w, "exacta");
#endif
    printf("\n");
    printf("  ----------------------------------------------------------------------------\n");
    for (i = 0; i <= n; i++) {
        printf("  %3d | %10.6f | %12.6f", i, lim(xs[i]), lim6(f(xs[i])));
        for (j = 0; j < nsel; j++) celda(ok[j][i], d[j][i], w);
#if USAR_DERIV
        ex = fder(ORDEN_DERIV, xs[i]);
        if (es_finito(ex)) printf(" | %*.6f", w, lim6(ex));
        else printf(" | %*s", w, "n/d");
#endif
        printf("%s\n", (i == i_eval) ? "   <- pedido" : "");
    }

    /* ---------------- Resultado ---------------- */
    printf("\n==============================================================================\n");
    printf("RESULTADO EN x%d = %g\n", i_eval, xs[i_eval]);
    printf("==============================================================================\n");
    for (j = 0; j < nsel; j++) {
        etiqueta(sel[j], et);
        printf("  %-11s: ", et);
        if (ok[j][i_eval])
            printf("%s ~ %.6f\n", nombre_der, lim6(d[j][i_eval]));
        else
            printf("[WARNING] no se puede calcular en el nodo i = %d con esta formula.\n", i_eval);
    }
    if (nsel == 1 && ok[0][i_eval])
        printf("  >>> RESULTADO: %s(%g) ~ %.6f\n", nombre_der, xs[i_eval], lim6(d[0][i_eval]));

    /* ---------------- Error ---------------- */
    printf("\n==============================================================================\n");
    printf("ERROR\n");
    printf("==============================================================================\n");
#if USAR_DERIV
    printf("Error en cada nodo:  e = exacta - aprox   (e > 0 subestima, e < 0 sobreestima)\n");
    printf("  %3s | %10s", "i", "xi");
    for (j = 0; j < nsel; j++) { etiqueta(sel[j], et); printf(" | %*s", w, et); }
    printf("\n");
    printf("  ----------------------------------------------------------------------------\n");
    for (i = 0; i <= n; i++) {
        printf("  %3d | %10.6f", i, lim(xs[i]));
        ex = fder(ORDEN_DERIV, xs[i]);
        for (j = 0; j < nsel; j++) celda(ok[j][i] && es_finito(ex), ex - d[j][i], w);
        printf("%s\n", (i == i_eval) ? "   <- pedido" : "");
    }

    printf("\nEn el nodo pedido (x%d = %g), error exacto contra teorico (Taylor):\n", i_eval, xs[i_eval]);
    printf("  %-11s | %12s | %12s | %12s | %s\n", "Formula", "e exacto", "e teorico", "|e| porc.", "Interpretacion");
    printf("  ------------------------------------------------------------------------------\n");
    ex = fder(ORDEN_DERIV, xs[i_eval]);
    for (j = 0; j < nsel; j++) {
        etiqueta(sel[j], et);
        if (!ok[j][i_eval] || !es_finito(ex)) {
            printf("  %-11s | %12s | %12s | %12s | n/d\n", et, "-", "-", "-");
            continue;
        }
        e = ex - d[j][i_eval];
        printf("  %-11s | %+12.6f | ", et, lim6(e));
        tiene_t = termino_error(sel[j], &q, &r, &Kc);
        m = tiene_t ? fder(q, xs[i_eval]) : 0.0;
        if (tiene_t && es_finito(m))
            printf("%+12.6f | ", lim6(-Kc * m * pow(h, r)));
        else
            printf("%12s | ", "n/d");
        if (fabs(ex) > TOL_CERO)
            printf("%11.4f%% | ", fabs(e) / fabs(ex) * 100.0);
        else
            printf("%12s | ", "n/d");
        printf("%s\n", (fabs(e) < 1e-9) ? "exacto" : (e > 0) ? "subestima" : "sobreestima");
    }
    printf("  (El error teorico usa solo el primer termino de Taylor: e ~ -K * f^(q) * h^r.)\n");

    /* ---------------- Convergencia ---------------- */
    printf("\n==============================================================================\n");
    printf("CONVERGENCIA EN x%d = %g   (se divide h a la mitad en cada fila)\n", i_eval, xs[i_eval]);
    printf("==============================================================================\n");
    printf("  Cociente = |e(h)| / |e(h/2)| ~ 2^r  si el error es O(h^r): 2 -> O(h), 4 -> O(h^2), 16 -> O(h^4).\n");
    printf("  %12s", "h");
    for (j = 0; j < nsel; j++) { etiqueta(sel[j], et); printf(" | %-15s %5s", et, "coc."); }
    printf("\n");
    printf("  ------------------------------------------------------------------------------\n");
    xe = xs[i_eval];
    hk = h;
    for (j = 0; j < 3; j++) ep[j] = -1.0;
    for (hh = 0; hh <= N_HALVINGS; hh++) {
        printf("  %12.6f", hk);
        for (j = 0; j < nsel; j++) {
            if (!ok[j][i_eval] || !es_finito(ex)) {
                printf(" | %15s %5s", "-", "-");
                continue;
            }
            x = aproximar(sel[j], xe, hk);
            e = fabs(ex - x);
            if (!es_finito(x)) {
                printf(" | %15s %5s", "n/d", "-");
                ep[j] = -1.0;
                continue;
            }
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
    printf("Error: no disponible (USAR_DERIV = 0, no se definio fder).\n");
    (void)xe; (void)hk; (void)e; (void)ep; (void)hh; (void)x; (void)ex; (void)m; (void)Kc; (void)q; (void)r; (void)tiene_t;
#endif

    return 0;
}