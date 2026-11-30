#include <stdio.h>
#include <math.h>

#define NOMBRE_F "dy/dx = -2*x*y"

double f(double x, double y)
{
    return -2.0 * x * y;
}

/* Opcional: solucion exacta y(x), para conocer el error global exacto.
   Poner USAR_EXACTA en 0 si no se conoce. */
#define USAR_EXACTA 1
#define NOMBRE_EXACTA "y(x) = e^(-x^2)"
double yexacta(double x)
{
    return exp(-x * x);
}

/* ----------------------------------------------------------------------------
   Parametros del calculo
   ---------------------------------------------------------------------------- */
#define MAX_N        1000      /* maximo de pasos que se guardan             */
#define FILAS_TABLA  25        /* filas maximas que se muestran en la tabla  */
#define N_REFINA     5         /* veces que se divide h a la mitad (tabla)   */
#define MAX_PASOS_REF 10000000 /* tope de pasos en la tabla de convergencia  */
#define TOL_CERO     1e-12     /* "es cero" para comparaciones               */
#define ERROR_ALTO   1.0       /* % de error a partir del cual se avisa      */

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

/* Un paso de RK2 desde (x, y) con paso h y parametro a2. Devuelve y(i+1). */
double paso_rk2(double x, double y, double h, double a2)
{
    double a1 = 1.0 - a2, p1 = 1.0 / (2.0 * a2), q11 = 1.0 / (2.0 * a2);
    double k1 = f(x, y);
    double k2 = f(x + p1 * h, y + q11 * k1 * h);
    return y + h * (a1 * k1 + a2 * k2);
}

/* RK2 hasta xf con n pasos, SIN guardar nada (para tablas comparativas y de
   convergencia). Devuelve 0 si algun valor deja de ser finito. */
int rk2_final(double x0, double xf, double y0, int n, double a2, double *yfin)
{
    double h = (xf - x0) / n, y = y0;
    int i;
    for (i = 0; i < n; i++) {
        y = paso_rk2(x0 + i * h, y, h, a2);
        if (!es_finito(y)) return 0;
    }
    *yfin = y;
    return 1;
}

/* Euler hasta xf con n pasos (solo para comparar) */
int euler_final(double x0, double xf, double y0, int n, double *yfin)
{
    double h = (xf - x0) / n, y = y0;
    int i;
    for (i = 0; i < n; i++) {
        y = y + h * f(x0 + i * h, y);
        if (!es_finito(y)) return 0;
    }
    *yfin = y;
    return 1;
}

/* Nombre del metodo segun a2 */
const char *nombre_metodo(double a2)
{
    if (fabs(a2 - 0.5) < 1e-12) return "Heun";
    if (fabs(a2 - 1.0) < 1e-12) return "Punto Medio";
    if (fabs(a2 - 2.0 / 3.0) < 1e-12) return "Ralston";
    return "generico";
}

int main(void)
{
    /* ---------------- Parametros ---------------- */
    double x0 = 0.0;         /* x inicial                         */
    double xf = 1.0;         /* x final                           */
    double y0 = 1.0;         /* dato inicial  y(x0) = y0          */
    int n = 5;               /* cantidad de pasos (h = (xf-x0)/n) */
    double a2 = 0.5;         /* parametro libre: 0.5 Heun, 1 Punto Medio, 2/3 Ralston */
    /* -------------------------------------------- */

    static double xs[MAX_N + 1], ys[MAX_N + 1];
    static double k1s[MAX_N + 1], x2s[MAX_N + 1], y2s[MAX_N + 1], k2s[MAX_N + 1];
    double a1, p1, q11, h, e, yex, y_aprox, v_exacta, e_porc;
    double y_cmp, yprev, yact, ratio, errprev, erract, dif, y_mitad;
    int i, j, paso_tabla, nn, k, tiene_prev, marcado;
    double lista_a2[3];
    const char *lista_nombre[3];

    /* ---------------- Validaciones ---------------- */
    if (!es_finito(x0) || !es_finito(xf) || !es_finito(y0) || !es_finito(a2)) {
        printf("[X] x0, xf, y0 y a2 deben ser numeros finitos.\n");
        return 1;
    }
    if (x0 >= xf) {
        printf("[X] Se requiere x0 < xf (x0 = %g, xf = %g).\n", x0, xf);
        return 1;
    }
    if (n < 1 || n > MAX_N) {
        printf("[X] n debe estar entre 1 y %d (n = %d).\n", MAX_N, n);
        return 1;
    }
    if (a2 <= 0.0) {
        printf("[X] Se requiere a2 > 0 (a2 = %g): p1 = q11 = 1/(2*a2) no esta definido; a2 = 0 seria Euler.\n", a2);
        return 1;
    }

    a1 = 1.0 - a2;
    p1 = 1.0 / (2.0 * a2);
    q11 = 1.0 / (2.0 * a2);
    h = (xf - x0) / n;

    /* ---------------- Calculo ---------------- */
    xs[0] = x0;
    ys[0] = y0;
    for (i = 0; i < n; i++) {
        xs[i + 1] = x0 + (i + 1) * h;
        k1s[i] = f(xs[i], ys[i]);
        if (!es_finito(k1s[i])) {
            printf("[X] f(x, y) no es finita en x%d = %g, y%d = %g (f = %g). El metodo se detiene.\n",
                   i, xs[i], i, ys[i], k1s[i]);
            return 1;
        }
        x2s[i] = xs[i] + p1 * h;                     /* abscisa de k2            */
        y2s[i] = ys[i] + q11 * k1s[i] * h;           /* ordenada de k2           */
        k2s[i] = f(x2s[i], y2s[i]);
        if (!es_finito(k2s[i])) {
            printf("[X] f(x, y) no es finita para k2: x = %g, y = %g (f = %g). El metodo se detiene.\n",
                   x2s[i], y2s[i], k2s[i]);
            return 1;
        }
        ys[i + 1] = ys[i] + h * (a1 * k1s[i] + a2 * k2s[i]);
        if (!es_finito(ys[i + 1])) {
            printf("[X] La solucion deja de ser finita en x%d = %g (y = %g).\n", i + 1, xs[i + 1], ys[i + 1]);
            printf("    Probar con un h mas chico (n mas grande): el metodo puede ser inestable.\n");
            return 1;
        }
    }
    y_aprox = ys[n];

    /* ---------------- Datos ---------------- */
    printf("==============================================================================\n");
    printf("METODO DE RUNGE-KUTTA DE ORDEN 2 (RK2)  -  variante: %s\n", nombre_metodo(a2));
    printf("==============================================================================\n");
    printf("DATOS\n");
    printf("  Ecuacion       : %s\n", NOMBRE_F);
    printf("  Dato inicial   : y(%g) = %g\n", x0, y0);
    printf("  Intervalo      : [x0, xf] = [%g, %g]\n", x0, xf);
    printf("  Pasos          : n = %d      Paso: h = (xf - x0)/n = %g\n", n, h);
#if USAR_EXACTA
    printf("  Sol. exacta    : %s\n", NOMBRE_EXACTA);
#endif
    printf("  Parametro libre: a2 = %g\n", a2);
    printf("  Constantes     : a1 = 1 - a2 = %g     p1 = q11 = 1/(2*a2) = %g\n", a1, p1);
    printf("  Formula        : y(i+1) = yi + h * ( a1*k1 + a2*k2 )\n");
    printf("                   k1 = f(xi, yi)\n");
    printf("                   k2 = f(xi + p1*h, yi + q11*k1*h)\n");
    if (a2 < 0.5 - 1e-12)
        printf("  [WARNING] a2 < 1/2 -> p1 > 1: k2 se evalua mas alla de x(i+1) (valido, pero poco usual).\n");

    /* ---------------- Verificacion de las constantes ---------------- */
    printf("\nVERIFICACION DE LAS CONSTANTES (condiciones de Taylor del apunte)\n");
    printf("  %-18s | %12s | %12s | %s\n", "Condicion", "valor", "esperado", "");
    printf("  ------------------------------------------------------------------\n");
    printf("  %-18s | %12.8f | %12.8f | %s\n", "a1 + a2 = 1", a1 + a2, 1.0,
           (fabs(a1 + a2 - 1.0) < 1e-12) ? "[OK]" : "[X]");
    printf("  %-18s | %12.8f | %12.8f | %s\n", "a2 * p1 = 1/2", a2 * p1, 0.5,
           (fabs(a2 * p1 - 0.5) < 1e-12) ? "[OK]" : "[X]");
    printf("  %-18s | %12.8f | %12.8f | %s\n", "a2 * q11 = 1/2", a2 * q11, 0.5,
           (fabs(a2 * q11 - 0.5) < 1e-12) ? "[OK]" : "[X]");

    /* ---------------- Detalle de cada paso ---------------- */
    paso_tabla = 1;
    if (n > FILAS_TABLA) paso_tabla = (n + FILAS_TABLA - 2) / (FILAS_TABLA - 1);
    printf("\nDETALLE DE CADA PASO (de xi a x(i+1))\n");
    printf("  %3s | %8s | %10s | %8s | %10s | %10s | %10s\n",
           "i", "xi", "k1", "xi+p1*h", "yi+q11*k1*h", "k2", "a1*k1+a2*k2");
    printf("  ------------------------------------------------------------------------------\n");
    for (i = 0; i < n; i++) {
        if (i % paso_tabla != 0 && i != n - 1) continue;
        printf("  %3d | %8.4f | %10.6f | %8.4f | %11.6f | %10.6f | %11.6f\n",
               i, lim(xs[i]), lim6(k1s[i]), lim(x2s[i]), lim6(y2s[i]), lim6(k2s[i]), lim6(a1 * k1s[i] + a2 * k2s[i]));
    }
    if (paso_tabla > 1)
        printf("  (n = %d: se muestra 1 de cada %d pasos y el ultimo.)\n", n, paso_tabla);

    /* ---------------- Tabla de iteraciones ---------------- */
    paso_tabla = 1;
    if (n + 1 > FILAS_TABLA) paso_tabla = (n + FILAS_TABLA - 2) / (FILAS_TABLA - 1);
    printf("\nITERACIONES\n");
    printf("  %3s | %9s | %13s", "i", "xi", "yi");
#if USAR_EXACTA
    printf(" | %13s | %13s", "y exacta", "e=exacta-yi");
#endif
    printf("\n");
    printf("  ------------------------------------------------------------------------------\n");
    for (i = 0; i <= n; i++) {
        if (i % paso_tabla != 0 && i != n) continue;
        printf("  %3d | %9.5f | %13.10f", i, lim(xs[i]), ys[i]);
#if USAR_EXACTA
        yex = yexacta(xs[i]);
        if (es_finito(yex)) printf(" | %13.10f | %+13.10f", yex, yex - ys[i]);
        else                printf(" | %13s | %13s", "n/d", "n/d");
#endif
        printf("\n");
    }
    if (paso_tabla > 1)
        printf("  (n = %d: se muestra 1 de cada %d filas y la ultima.)\n", n, paso_tabla);

    /* ---------------- Resultado ---------------- */
    printf("\n==============================================================================\n");
    printf("RESULTADO\n");
    printf("==============================================================================\n");
    printf("  >>> RESULTADO: y(%g) ~ %.10f      (RK2 %s, n = %d pasos, h = %g)\n",
           xf, y_aprox, nombre_metodo(a2), n, h);
    /* Aviso de inestabilidad: si con h/2 el resultado cambia mas de la mitad, h es demasiado grande */
    if (!rk2_final(x0, xf, y0, 2 * n, a2, &y_mitad))
        printf("  [WARNING] Con h/2 la solucion deja de ser finita: h es demasiado grande (posible inestabilidad).\n");
    else if (fabs(y_mitad - y_aprox) > TOL_CERO &&
             fabs(y_mitad - y_aprox) > 0.5 * ((fabs(y_aprox) > fabs(y_mitad)) ? fabs(y_aprox) : fabs(y_mitad)))
        printf("  [WARNING] y(%g) con h y con h/2 difieren mas del 50%% (%g y %g): h es demasiado grande (posible inestabilidad).\n",
               xf, y_aprox, y_mitad);

    /* ---------------- Error ---------------- */
    printf("\n==============================================================================\n");
    printf("ERROR\n");
    printf("==============================================================================\n");
#if USAR_EXACTA
    v_exacta = yexacta(xf);
    if (!es_finito(v_exacta)) {
        printf("Error exacto: no disponible (la solucion exacta no es finita en xf).\n");
    } else {
        e = v_exacta - y_aprox;
        printf("Error exacto en xf = %g (se conoce la solucion exacta):\n", xf);
        printf("  Valor exacto            : y_exacta(%g) = %.10f\n", xf, v_exacta);
        printf("  Valor aproximado        : y_aprox(%g)  = %.10f\n", xf, y_aprox);
        printf("  e = y_exacta - y_aprox  : %+.10f   (|e| = %.10f)\n", e, fabs(e));
        if (fabs(v_exacta) > TOL_CERO) {
            e_porc = fabs(e) / fabs(v_exacta) * 100.0;
            printf("  Error porcentual        : %.4f%%\n", e_porc);
            if (e_porc > ERROR_ALTO)
                printf("  [WARNING] Error mayor a %g%%: conviene un h mas chico (n mas grande) o RK4.\n", ERROR_ALTO);
        } else {
            printf("  Error porcentual        : n/d (el valor exacto es 0)\n");
        }
        if (fabs(e) < 1e-9)
            printf("  Interpretacion          : RK2 dio el valor EXACTO.\n");
        else if (e > 0)
            printf("  Interpretacion          : e > 0 -> RK2 SUBESTIMA la solucion.\n");
        else
            printf("  Interpretacion          : e < 0 -> RK2 SOBREESTIMA la solucion.\n");

        /* Comparacion entre variantes de RK2 y Euler (mismo n) */
        lista_a2[0] = 0.5;       lista_nombre[0] = "Heun (a2=1/2)";
        lista_a2[1] = 2.0 / 3.0; lista_nombre[1] = "Ralston (a2=2/3)";
        lista_a2[2] = 1.0;       lista_nombre[2] = "P. Medio (a2=1)";
        printf("\nComparacion (mismo n = %d):\n", n);
        printf("  %-18s | %10s | %14s | %12s\n", "Metodo", "evaluac. f", "y(xf)", "|e| exacto");
        printf("  ------------------------------------------------------------------\n");
        if (euler_final(x0, xf, y0, n, &y_cmp))
            printf("  %-18s | %10d | %14.6f | %12.8f\n", "Euler", n, lim6(y_cmp), lim(fabs(v_exacta - y_cmp)));
        marcado = 0;
        for (j = 0; j < 3; j++) {
            if (rk2_final(x0, xf, y0, n, lista_a2[j], &y_cmp)) {
                printf("  %-18s | %10d | %14.6f | %12.8f%s\n", lista_nombre[j], 2 * n, lim6(y_cmp),
                       lim(fabs(v_exacta - y_cmp)), (fabs(a2 - lista_a2[j]) < 1e-12) ? "   <- este" : "");
                if (fabs(a2 - lista_a2[j]) < 1e-12) marcado = 1;
            }
        }
        if (!marcado)
            printf("  %-18s | %10d | %14.6f | %12.8f   <- este\n", "RK2 (a2 elegido)", 2 * n, lim6(y_aprox), lim(fabs(e)));
    }
#else
    printf("Error exacto: no disponible (USAR_EXACTA = 0, no se conoce la solucion exacta).\n");
    printf("  Se puede estimar el error con la columna Dif de la tabla de convergencia.\n");
    (void)v_exacta; (void)e; (void)e_porc; (void)yex; (void)y_cmp; (void)j; (void)marcado; (void)lista_a2; (void)lista_nombre;
#endif
    printf("\nError de truncamiento (apunte, por Taylor): local O(h^3) por paso;  global O(h^2) al llegar a xf.\n");

    /* ---------------- Convergencia ---------------- */
    printf("\n==============================================================================\n");
    printf("CONVERGENCIA (se divide h a la mitad en cada fila)\n");
    printf("==============================================================================\n");
    printf("  Dif = |y(h) - y(h/2)| sirve de estimacion del error aun sin conocer la solucion exacta.\n");
    printf("  %7s | %11s | %14s", "n", "h", "y(xf)");
#if USAR_EXACTA
    printf(" | %12s | %6s", "|e| exacto", "coc.");
#endif
    printf(" | %12s\n", "Dif");
    printf("  ------------------------------------------------------------------------------\n");
    tiene_prev = 0;
    yprev = 0.0;
    errprev = 0.0;
    nn = n;
    for (k = 0; k <= N_REFINA; k++) {
        if (nn > MAX_PASOS_REF) {
            printf("  (se corta: n supera %d pasos)\n", MAX_PASOS_REF);
            break;
        }
        if (!rk2_final(x0, xf, y0, nn, a2, &yact)) {
            printf("  %7d | %11.6f | %14s\n", nn, (xf - x0) / nn, "no finito");
            tiene_prev = 0;
            nn *= 2;
            continue;
        }
        printf("  %7d | %11.6f | %14.6f", nn, (xf - x0) / nn, lim6(yact));
#if USAR_EXACTA
        if (es_finito(yexacta(xf))) {
            erract = fabs(yexacta(xf) - yact);
            ratio = (tiene_prev && erract > TOL_CERO) ? errprev / erract : 0.0;
            if (tiene_prev && erract > TOL_CERO)
                printf(" | %12.8f | %6.2f", erract, ratio);
            else
                printf(" | %12.8f | %6s", erract, "-");
            errprev = erract;
        } else {
            printf(" | %12s | %6s", "n/d", "-");
        }
#endif
        if (tiene_prev) {
            dif = fabs(yprev - yact);
            printf(" | %12.8f", dif);
        } else {
            printf(" | %12s", "-");
        }
        printf("\n");
        yprev = yact;
        tiene_prev = 1;
        nn *= 2;
    }
#if USAR_EXACTA
    printf("  coc. = |e(h)| / |e(h/2)| ~ 4  -> error global de orden h^2 (RK2).\n");
#else
    (void)ratio; (void)errprev; (void)erract;
#endif

    return 0;
}