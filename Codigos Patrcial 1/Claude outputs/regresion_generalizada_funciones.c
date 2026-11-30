/* ============================================================================
 * REGRESION POR MINIMOS CUADRADOS CON LAS FUNCIONES QUE VOS ELIJAS
 *
 *   f(x) = c0*F0(x) + c1*F1(x) + ... + cn*Fn(x)
 *
 * PARA USARLO SOLO TOCAS 2 BLOQUES (marcados con >>> abajo):
 *   >>> 1) FUNCIONES: una linea F(...) por cada funcion base. Se escribe en C
 *          usando "x" como variable. No hace falta contar nada: la cantidad
 *          de coeficientes se calcula sola.
 *   >>> 2) DATOS: los arreglos xi[] e yi[] (TAM se calcula solo).
 *
 * Ejemplos de funciones F(...):
 *   F(1.0)      -> constante         F(x)         -> x
 *   F(x*x)      -> x^2               F(1.0/x)     -> 1/x
 *   F(sin(x))   -> sin(x)            F(cos(x))    -> cos(x)
 *   F(exp(x))   -> e^x               F(log(x))    -> ln(x)
 *   F(pow(x,3)) -> x^3               F(sqrt(x))   -> raiz de x
 *   (poner 1.0 y no 1; y 1.0/x y no 1/x, para que no divida enteros)
 *
 * Sistema normal:  A[j][k] = sum PHI_j(xi)*PHI_k(xi)    b[j] = sum yi*PHI_j(xi)
 * Se resuelve con eliminacion gaussiana con pivoteo. Imprime A, b, coeficientes,
 * St, Sr y r.
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

#define MOSTRAR_PASOS 1  /* 1: imprime cada paso de la eliminacion gaussiana  (0: no) */
#define MOSTRAR_TABLA 1  /* 1: imprime tabla xi, yi, f(xi), error, error^2   (0: no) */
#define R_MIN 0.95   /* r minimo para decir que ajusta bien (se puede cambiar) */

/* >>> 1) FUNCIONES BASE (una por linea, terminar cada linea con \ salvo la ultima) */
#define FUNCIONES \
    F(1.0)        \
    F(x)          \
    F(1.0/x)

/* >>> 2) DATOS */
static double xi[] = {1, 1.5, 2, 3, 4, 5};
static double yi[] = {5.04, 7.28, 9.56, 13.61, 17.82, 21.76};

/* ===================== de aca para abajo no hace falta tocar ===================== */
#define TAM ((int)(sizeof(xi) / sizeof(xi[0])))

#define F(e) +1
enum { NCOEF = 0 FUNCIONES };   /* cantidad de funciones, calculada sola */
#undef F

static double phi(int k, double x) {
    int j = 0;
#define F(e) if (k == j++) return (e);
    FUNCIONES
#undef F
    return 0.0;
}

static const char *nombres[NCOEF] = {
#define F(e) #e,
    FUNCIONES
#undef F
};

static void imprimir_aumentada(double A[NCOEF][NCOEF], double b[NCOEF]) {
    int i, j;
    for (i = 0; i < NCOEF; i++) {
        printf("Fila %d |", i);
        for (j = 0; j < NCOEF; j++) printf(" %14.6f", A[i][j]);
        printf(" | %14.6f\n", b[i]);
    }
}

/* Eliminacion gaussiana con pivoteo parcial. Devuelve 0 si es singular. */
int gauss(double A_in[NCOEF][NCOEF], double b_in[NCOEF], double x[NCOEF]) {
    double A[NCOEF][NCOEF], b[NCOEF], factor, suma, tmp;
    int i, j, k, m, n = NCOEF;

    for (i = 0; i < n; i++) {
        b[i] = b_in[i];
        for (j = 0; j < n; j++) A[i][j] = A_in[i][j];
    }
    if (MOSTRAR_PASOS) {
        printf("\nMatriz aumentada inicial:\n");
        imprimir_aumentada(A, b);
    }
    for (i = 0; i < n; i++) {
        m = i;
        for (k = i + 1; k < n; k++)
            if (fabs(A[k][i]) > fabs(A[m][i])) m = k;
        if (fabs(A[m][i]) < 1e-12) {
            printf("[X] Sistema sin solucion unica (columna %d sin pivote valido)\n", i);
            return 0;
        }
        if (m != i) {
            for (j = 0; j < n; j++) { tmp = A[i][j]; A[i][j] = A[m][j]; A[m][j] = tmp; }
            tmp = b[i]; b[i] = b[m]; b[m] = tmp;
            if (MOSTRAR_PASOS) printf("\nIntercambio de filas %d <-> %d (pivoteo parcial)\n", i, m);
        }
        for (j = i + 1; j < n; j++) {
            factor = A[j][i] / A[i][i];
            for (k = i; k < n; k++) A[j][k] -= factor * A[i][k];
            b[j] -= factor * b[i];
        }
        if (MOSTRAR_PASOS) {
            printf("\nDespues de eliminar la columna %d:\n", i);
            imprimir_aumentada(A, b);
        }
    }
    for (i = n - 1; i >= 0; i--) {
        suma = 0.0;
        for (j = i + 1; j < n; j++) suma += A[i][j] * x[j];
        x[i] = (b[i] - suma) / A[i][i];
    }
    return 1;
}

int main(void) {
    double A[NCOEF][NCOEF], b[NCOEF], c[NCOEF];
    double fi[TAM], ym = 0.0, Sr = 0.0, St = 0.0, r, r2;
    int i, j, k;

    /* ---- sistema normal ---- */
    for (j = 0; j < NCOEF; j++) {
        b[j] = 0.0;
        for (k = 0; k < NCOEF; k++) A[j][k] = 0.0;
        for (i = 0; i < TAM; i++) {
            b[j] += yi[i] * phi(j, xi[i]);
            for (k = 0; k < NCOEF; k++)
                A[j][k] += phi(j, xi[i]) * phi(k, xi[i]);
        }
    }

    printf("Matriz de coeficientes | vector independiente\n");
    for (j = 0; j < NCOEF; j++) {
        for (k = 0; k < NCOEF; k++) printf("%12.3f ", A[j][k]);   /* %.3f: 3 decimales */
        printf("| %12.3f\n", b[j]);
    }

    if (!gauss(A, b, c)) { printf("Sistema singular\n"); return 1; }

    printf("\nSolucion:\n");
    for (j = 0; j < NCOEF; j++) printf("%c = %.10f      (acompana a %s)\n", 'a' + j, c[j], nombres[j]);

    /* ---- St, Sr, r ---- */
    for (i = 0; i < TAM; i++) ym += yi[i];
    ym /= TAM;
    for (i = 0; i < TAM; i++) {
        fi[i] = 0.0;
        for (j = 0; j < NCOEF; j++) fi[i] += c[j] * phi(j, xi[i]);
        Sr += (yi[i] - fi[i]) * (yi[i] - fi[i]);
        St += (yi[i] - ym) * (yi[i] - ym);
    }
    r2 = 1.0 - Sr / St;

    if (MOSTRAR_TABLA) {
        printf("\nTABLA DE DATOS Y AJUSTE\n");
        printf("%3s | %8s | %8s | %14s | %14s | %14s\n", "i", "xi", "yi", "f(xi)", "error", "error^2");
        for (i = 0; i < TAM; i++) {
            double err = yi[i] - fi[i];
            printf("%3d | %8.4f | %8.4f | %14.10f | %14.10f | %14.10f\n", i, xi[i], yi[i], fi[i], err, err * err);
        }
    }

    r = sqrt((St - Sr) / St);
    printf("\nSt  = %.10f\nSr  = %.10f\nr   = %.10f\nr^2 = %.10f\n", St, Sr, r, r2);

    /* ---- conclusion: r cerca de 1 y Sr chico frente a St ---- */
    if (r >= R_MIN)
        printf("\nAJUSTA SATISFACTORIAMENTE: r = %.5f (>= %.2f) y Sr (%.4f) es muy chico frente a St (%.4f)\n", r, R_MIN, Sr, St);
    else
        printf("\nNO AJUSTA BIEN: r = %f (< %.2f) o no se pudo calcular\n", r, R_MIN);
    return 0;
}
