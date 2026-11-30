#include <stdio.h>
#include <math.h>
#include <stdlib.h>

#define MAX_NODOS 20
#define MAX_SUB   (MAX_NODOS - 1)
#define MAXSYS    (3 * MAX_SUB)
#define TOL_NODOS 1e-12
#define TOL_SINGULAR 1e-10
#define TOL_REL      1e-10   /* tolerancia RELATIVA de las verificaciones (contra la magnitud de los terminos) */

#define MOSTRAR_SISTEMA 0   /* 1: imprime la matriz aumentada [A|b] del sistema armado */
#define MOSTRAR_PASOS   0   /* 1: imprime [A|b] despues de cada eliminacion gaussiana  */

/* ----------------------------------------------------------------------------
   Opcional: si se conoce la funcion real, poner USAR_F_REAL en 1 y definir
   f_real(x) para ver el error |f(x) - S(x)| en cada x_hat.
   ---------------------------------------------------------------------------- */
#define USAR_F_REAL 0

double f_real(double x)
{
    return x + 2.0 / x;   /* ejemplo: cambiar por la funcion del ejercicio */
}

void calcular_errores(double aprox, double exacto)
{
    double error_absoluto = fabs(exacto - aprox);
    printf("Error absoluto exacto: %.10f\n", error_absoluto);
    if (exacto != 0.0)
        printf("Error porcentual exacto: %.8f%%\n", error_absoluto / fabs(exacto) * 100.0);
}

/* Signo para imprimir polinomios sin "-0.0000" */
char signo(double v)
{
    return (v < -5e-5) ? '-' : '+';
}

/* Evita imprimir "-0.0000" cuando |valor| < 5e-5 (solo para mostrar con %.4f) */
double lim4(double v)
{
    return (fabs(v) < 5e-5) ? 0.0 : v;
}

/* ----------------------------------------------------------------------------
   Escalas de comparacion: magnitud de los terminos de fk y f'k (con x = max|xi| y |coeficientes|).
   Las verificaciones usan tolerancias RELATIVAS a esta escala: asi no dan falsas alarmas con xi o yi grandes.
   ---------------------------------------------------------------------------- */
void escalas(int n, double xi[], double z[], double esc[2])
{
    int k;
    double xmax, a, b, c, t;

    xmax = (fabs(xi[0]) > fabs(xi[n])) ? fabs(xi[0]) : fabs(xi[n]);
    esc[0] = esc[1] = 1.0;
    for (k = 0; k < n; k++) {
        a = fabs(z[3 * k]);
        b = fabs(z[3 * k + 1]);
        c = fabs(z[3 * k + 2]);
        t = (a * xmax + b) * xmax + c;
        if (t > esc[0]) esc[0] = t;
        t = 2.0 * a * xmax + b;
        if (t > esc[1]) esc[1] = t;
    }
}

/* ----------------------------------------------------------------------------
   Imprime la matriz aumentada [A|b] de tamano tam x tam, con las incognitas
   (a0 b0 c0 a1 b1 c1 ...) como encabezado de columnas.
   ---------------------------------------------------------------------------- */
void imprimir_matriz_aumentada(int tam, double A[MAXSYS][MAXSYS], double b[])
{
    int i, j;
    char nombre[16];

    printf("%8s |", "");
    for (j = 0; j < tam; j++) {
        sprintf(nombre, "%c%d", (j % 3 == 0) ? 'a' : (j % 3 == 1) ? 'b' : 'c', j / 3);
        printf("%8s", nombre);
    }
    printf(" |%9s\n", "b");
    for (i = 0; i < tam; i++) {
        printf("Fila %2d  |", i);
        for (j = 0; j < tam; j++)
            printf("%8.3f", lim4(A[i][j]));
        printf(" |%9.3f\n", lim4(b[i]));
    }
}

/* ----------------------------------------------------------------------------
   Eliminacion Gaussiana con pivoteo parcial (misma logica que la ya
   estandarizada). Modifica A y b. Devuelve 1 si resolvio, 0 si es singular.
   ---------------------------------------------------------------------------- */
int eliminacion_gaussiana(int n, double A[MAXSYS][MAXSYS], double b[], double x[], int mostrar_pasos)
{
    int i, j, k, max_index;
    double factor, suma, aux;

    if (mostrar_pasos) {
        printf("\nMatriz aumentada inicial:\n");
        imprimir_matriz_aumentada(n, A, b);
    }

    for (i = 0; i < n; i++) {
        max_index = i;
        for (j = i + 1; j < n; j++)
            if (fabs(A[j][i]) > fabs(A[max_index][i])) max_index = j;

        if (fabs(A[max_index][i]) < TOL_SINGULAR) {
            printf("[X] El sistema no tiene solucion unica (columna %d sin pivote valido).\n", i);
            return 0;
        }

        if (max_index != i) {
            for (k = 0; k < n; k++) {
                aux = A[i][k]; A[i][k] = A[max_index][k]; A[max_index][k] = aux;
            }
            aux = b[i]; b[i] = b[max_index]; b[max_index] = aux;
            if (mostrar_pasos)
                printf("\nIntercambio de filas %d <-> %d (pivoteo parcial)\n", i, max_index);
        }

        for (j = i + 1; j < n; j++) {
            factor = A[j][i] / A[i][i];
            for (k = i; k < n; k++)
                A[j][k] -= factor * A[i][k];
            b[j] -= factor * b[i];
        }

        if (mostrar_pasos) {
            printf("\nDespues de eliminar la columna %d:\n", i);
            imprimir_matriz_aumentada(n, A, b);
        }
    }

    for (i = n - 1; i >= 0; i--) {   /* sustitucion hacia atras */
        suma = 0.0;
        for (j = i + 1; j < n; j++)
            suma += A[i][j] * x[j];
        x[i] = (b[i] - suma) / A[i][i];
    }
    return 1;
}

/* ----------------------------------------------------------------------------
   Valida los nodos: al menos 2, ordenados por xi (si no, los ordena con
   warning) y sin repetidos. Devuelve 1 si estan bien, 0 si hay problema duro.
   ---------------------------------------------------------------------------- */
int validar_nodos(int npuntos, double xi[], double yi[])
{
    int i, j;
    int desordenado = 0;
    double aux;

    if (npuntos < 2) {
        printf("[X] Se necesitan al menos 2 nodos para armar un subintervalo.\n");
        return 0;
    }
    if (npuntos > MAX_NODOS) {
        printf("[X] Hay %d nodos y el maximo es MAX_NODOS = %d. Aumentar MAX_NODOS.\n", npuntos, MAX_NODOS);
        return 0;
    }

    for (i = 0; i < npuntos - 1; i++)
        if (xi[i + 1] < xi[i]) desordenado = 1;

    if (desordenado) {
        printf("[WARNING] Los nodos no estaban ordenados por xi. Se reordenan automaticamente.\n");
        for (i = 0; i < npuntos - 1; i++) {
            for (j = 0; j < npuntos - 1 - i; j++) {
                if (xi[j] > xi[j + 1]) {
                    aux = xi[j]; xi[j] = xi[j + 1]; xi[j + 1] = aux;
                    aux = yi[j]; yi[j] = yi[j + 1]; yi[j + 1] = aux;
                }
            }
        }
    }

    for (i = 0; i < npuntos - 1; i++) {
        if (fabs(xi[i + 1] - xi[i]) < TOL_NODOS) {
            printf("[X] Hay nodos xi repetidos (x%d = x%d = %g). No se puede construir el spline.\n",
                   i, i + 1, xi[i]);
            return 0;
        }
    }
    return 1;
}

/* ----------------------------------------------------------------------------
   Arma el sistema A*z = b de tamano 3n x 3n (n = cantidad de subintervalos).
   ---------------------------------------------------------------------------- */
void armar_sistema(int n, double xi[], double yi[], double A[MAXSYS][MAXSYS], double b[])
{
    int i, j, k, fila;
    int tam = 3 * n;

    for (i = 0; i < tam; i++) {
        b[i] = 0.0;
        for (j = 0; j < tam; j++) A[i][j] = 0.0;
    }

    /* (2n) Ajuste a los nodos: filas pares -> fk(xk) = yk ; impares -> fk(xk+1) = yk+1 */
    for (k = 0; k < n; k++) {
        for (j = 0; j < 3; j++) {
            A[2 * k][3 * k + j]     = pow(xi[k], 2 - j);
            A[2 * k + 1][3 * k + j] = pow(xi[k + 1], 2 - j);
        }
        b[2 * k]     = yi[k];
        b[2 * k + 1] = yi[k + 1];
    }

    /* (n-1) Derivada continua en nodos interiores: f'k(xk+1) - f'k+1(xk+1) = 0
             2*ak*x + bk  -  (2*ak+1*x + bk+1) = 0   -> filas 2n, ..., 3n-2 */
    for (k = 0; k < n - 1; k++) {
        fila = 2 * n + k;
        A[fila][3 * k]     =  2.0 * xi[k + 1];
        A[fila][3 * k + 1] =  1.0;
        A[fila][3 * k + 3] = -2.0 * xi[k + 1];
        A[fila][3 * k + 4] = -1.0;
        b[fila] = 0.0;
    }

    /* (1) Condicion normal: f0''(x0) = 2*a0 = 0  ->  a0 = 0   (fila 3n-1) */
    A[3 * n - 1][0] = 1.0;
    b[3 * n - 1] = 0.0;
}

/* ----------------------------------------------------------------------------
   Evalua el spline en x_hat. n = cantidad de subintervalos.
   Devuelve S(x_hat); en *k_out el subintervalo usado y en *extrapola 1 si
   x_hat esta fuera de [x0, xn].
   ---------------------------------------------------------------------------- */
double evaluar_spline_cuadratico(int n, double xi[], double z[],
                                 double x_hat, int *k_out, int *extrapola)
{
    int j, k = -1;

    /* Paso I: encontrar k tal que xk <= x_hat <= xk+1 */
    for (j = 0; j < n; j++) {
        if (xi[j] <= x_hat && x_hat <= xi[j + 1]) {
            k = j;
            break;
        }
    }

    *extrapola = 0;
    if (k == -1) {
        *extrapola = 1;
        k = (x_hat < xi[0]) ? 0 : n - 1;
    }
    *k_out = k;

    /* Paso II: evaluar fk(x_hat) = ak*x^2 + bk*x + ck */
    return (z[3 * k] * x_hat + z[3 * k + 1]) * x_hat + z[3 * k + 2];
}

void mostrar_tabla(int n, double xi[], double z[])
{
    int k;
    double dprev, dsig, salto1, salto2, esc[2];

    escalas(n, xi, z, esc);

    printf("==============================================================================\n");
    printf("SPLINE CUADRATICO: UN POLINOMIO DE GRADO 2 POR SUBINTERVALO\n");
    printf("==============================================================================\n");
    printf("%3s | %17s | %10s | %10s | %10s\n", "k", "[xk, xk+1]", "ak", "bk", "ck");
    printf("------------------------------------------------------------------------------\n");
    for (k = 0; k < n; k++) {
        printf("%3d | [%7.3f,%7.3f] | %10.4f | %10.4f | %10.4f\n",
               k, xi[k], xi[k + 1], lim4(z[3 * k]), lim4(z[3 * k + 1]), lim4(z[3 * k + 2]));
    }

    printf("\nPolinomios:\n");
    for (k = 0; k < n; k++) {
        printf("  f%d(x) = %.4f*x^2 %c %.4f*x %c %.4f\n",
               k, lim4(z[3 * k]), signo(z[3 * k + 1]), fabs(z[3 * k + 1]),
               signo(z[3 * k + 2]), fabs(z[3 * k + 2]));
    }

    /* Saltos de f' y f'' en cada nodo interior */
    if (n > 1) {
        printf("\nContinuidad en los nodos interiores:\n");
        for (k = 1; k < n; k++) {
            dprev = 2.0 * z[3 * (k - 1)] * xi[k] + z[3 * (k - 1) + 1];   /* f'k-1(xk) */
            dsig  = 2.0 * z[3 * k] * xi[k] + z[3 * k + 1];               /* f'k(xk)   */
            salto1 = dsig - dprev;
            salto2 = 2.0 * z[3 * k] - 2.0 * z[3 * (k - 1)];              /* f''k - f''k-1 */
            printf("  nodo x%d = %.4f: salto de f' = %+.4f %s | salto de f'' = %+.4f%s\n",
                   k, xi[k], lim4(salto1), (fabs(salto1) < TOL_REL * esc[1]) ? "[OK]" : "[X]",
                   lim4(salto2), (fabs(salto2) < 1e-8) ? "" : "  <- f'' discontinua");
        }
    }
}

int main(void)
{
    /* ---------------- Parametros ---------------- */
    int npuntos = 4;                                   /* cantidad de nodos (n+1) */
    double xi[MAX_NODOS] = {0, 2, 3, 7};
    double yi[MAX_NODOS] = {1, 5, 2, 10};
    int nhats = 3;                                     /* cantidad de puntos a interpolar */
    double x_hats[MAX_NODOS] = {1, 2.5, 5};
    /* -------------------------------------------- */

    static double A[MAXSYS][MAXSYS], A_orig[MAXSYS][MAXSYS];
    double b[MAXSYS], b_orig[MAXSYS], z[MAXSYS];
    double y_hat, residuo, fila_suma, dprev, dsig, esc[2], err_nodos, err1, err2, ymax1, nA, nz, nb, escala_res;
    int n, tam, i, j, k, h, extrapola, pasa_nodos, deriv_ok;

    if (nhats < 0 || nhats > MAX_NODOS) {
        printf("[X] nhats debe estar entre 0 y MAX_NODOS = %d (nhats = %d).\n", MAX_NODOS, nhats);
        return 1;
    }
    if (!validar_nodos(npuntos, xi, yi)) {
        printf("[X] No se pudo construir el spline.\n");
        return 1;
    }
    n = npuntos - 1;   /* subintervalos */
    tam = 3 * n;       /* incognitas / ecuaciones */

    printf("Nodos: %d  ->  subintervalos: n = %d  ->  incognitas: 3n = %d\n\n", npuntos, n, tam);

    armar_sistema(n, xi, yi, A, b);

    for (i = 0; i < tam; i++) {            /* copia para verificar el residuo despues */
        b_orig[i] = b[i];
        for (j = 0; j < tam; j++) A_orig[i][j] = A[i][j];
    }

#if MOSTRAR_SISTEMA
    printf("Sistema A*z = b armado (z = [a0 b0 c0 a1 b1 c1 ...]):\n");
    imprimir_matriz_aumentada(tam, A, b);
    printf("\n");
#endif

    if (!eliminacion_gaussiana(tam, A, b, z, MOSTRAR_PASOS)) {
        printf("[X] No se pudo resolver el sistema.\n");
        printf("    Si los xi son muy grandes (p.ej. 5000 o mas) la matriz queda casi singular: probar restando un valor fijo a todos los xi.\n");
        return 1;
    }

    mostrar_tabla(n, xi, z);

    /* ---------------- Verificaciones ---------------- */
    /* Tolerancias RELATIVAS a la magnitud de los terminos de los polinomios (ver escalas) */
    escalas(n, xi, z, esc);
    ymax1 = 1.0;
    for (k = 0; k <= n; k++)
        if (fabs(yi[k]) > ymax1) ymax1 = fabs(yi[k]);
    pasa_nodos = 1;
    err_nodos = 0.0;
    for (k = 0; k < n; k++) {
        err1 = fabs((z[3*k] * xi[k] + z[3*k+1]) * xi[k] + z[3*k+2] - yi[k]);
        err2 = fabs((z[3*k] * xi[k+1] + z[3*k+1]) * xi[k+1] + z[3*k+2] - yi[k+1]);
        if (err1 > err_nodos) err_nodos = err1;
        if (err2 > err_nodos) err_nodos = err2;
        if (err1 > TOL_REL * esc[0] || err2 > TOL_REL * esc[0]) pasa_nodos = 0;
    }
    deriv_ok = 1;
    for (k = 1; k < n; k++) {
        dprev = 2.0 * z[3*(k-1)] * xi[k] + z[3*(k-1)+1];
        dsig  = 2.0 * z[3*k] * xi[k] + z[3*k+1];
        if (fabs(dsig - dprev) > TOL_REL * esc[1]) deriv_ok = 0;
    }
    residuo = 0.0;                          /* ||A*z - b||_2 sobre el sistema original */
    for (i = 0; i < tam; i++) {
        fila_suma = 0.0;
        for (j = 0; j < tam; j++) fila_suma += A_orig[i][j] * z[j];
        residuo += (fila_suma - b_orig[i]) * (fila_suma - b_orig[i]);
    }
    residuo = sqrt(residuo);
    nA = 0.0;                               /* escala del residuo: ||A||_F * ||z||_2 + ||b||_2 */
    nz = 0.0;
    nb = 0.0;
    for (i = 0; i < tam; i++) {
        nz += z[i] * z[i];
        nb += b_orig[i] * b_orig[i];
        for (j = 0; j < tam; j++) nA += A_orig[i][j] * A_orig[i][j];
    }
    escala_res = sqrt(nA) * sqrt(nz) + sqrt(nb);

    printf("\nVerificaciones:\n");
    printf("  Cada fk pasa por sus dos nodos : %s\n", pasa_nodos ? "[OK]" : "[X] NO pasa por los nodos");
    printf("  f' continua en nodos interiores: %s\n", deriv_ok ? "[OK]" : "[X] f' discontinua");
    printf("  Residuo ||A*z - b||_2 = %.3e : %s\n", residuo,
           (residuo > TOL_REL * escala_res) ? "[WARNING] residuo alto, revisar el sistema" : "[OK]");
    if (err_nodos > 1e-9 * ymax1)
        printf("  [WARNING] Error de ajuste en los nodos = %.1e: los xi son grandes y la matriz queda mal condicionada;\n"
               "            los ultimos decimales pueden no ser confiables (probar restando un valor fijo a todos los xi).\n", err_nodos);

    /* ---------------- Interpolacion ---------------- */
    printf("\n==============================================================================\n");
    printf("INTERPOLACION\n");
    printf("==============================================================================\n");
    for (h = 0; h < nhats; h++) {
        y_hat = evaluar_spline_cuadratico(n, xi, z, x_hats[h], &k, &extrapola);

        printf("\nDATO: x = %g   -> se busca f(%g)\n", x_hats[h], x_hats[h]);
        printf("------------------------------------------------------------------------------\n");
        if (extrapola)
            printf("  [WARNING] x = %g esta fuera de [%g, %g]: es EXTRAPOLACION, pierde precision.\n",
                   x_hats[h], xi[0], xi[npuntos - 1]);
        printf("  Subintervalo : k = %d  ->  [%g, %g]\n", k, xi[k], xi[k + 1]);
        printf("  Polinomio    : f%d(x) = %.4f*x^2 %c %.4f*x %c %.4f\n", k,
               lim4(z[3*k]), signo(z[3*k+1]), fabs(z[3*k+1]), signo(z[3*k+2]), fabs(z[3*k+2]));
        printf("  Calculo      : f%d(%g) = %.4f*(%g)^2 %c %.4f*(%g) %c %.4f\n", k, x_hats[h],
               lim4(z[3*k]), x_hats[h], signo(z[3*k+1]), fabs(z[3*k+1]), x_hats[h],
               signo(z[3*k+2]), fabs(z[3*k+2]));
        printf("  >>> RESULTADO: f(%g) = %.10f\n", x_hats[h], y_hat);
#if USAR_F_REAL
        printf("  Valor real   : f(%g) = %.10f\n", x_hats[h], f_real(x_hats[h]));
        calcular_errores(y_hat, f_real(x_hats[h]));
#endif
    }

    return 0;
}
