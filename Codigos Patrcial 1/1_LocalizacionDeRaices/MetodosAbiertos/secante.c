/* ============================================================================
 * METODO DE LA SECANTE
 *
 * Como Newton-Raphson pero sin necesitar f'(x): aproxima la pendiente con
 * la recta secante entre los dos ultimos puntos (x0, f(x0)) y (x1, f(x1)).
 * A diferencia de biseccion/regla falsa, x0 y x1 NO tienen que encerrar la
 * raiz (no hace falta cambio de signo).
 *
 * Version en C equivalente a Secante.py.
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

double f(double x) {
    return exp(-x) - x;
}

/*
 * Metodo de la secante.
 * Devuelve la raiz por retorno; iteracion, error, error_abs y convergio por puntero.
 */
double secante(double x0, double x1, double tol, int max_iter, double denom_min,
               int *iteracion_out, double *error_out, double *error_abs_out,
               int *convergio_out) {
    int iteracion;
    double f_x0, f_x1, denominador, x2, error, error_abs, denominador_err, f_final;
    int convergio;

    iteracion = 0;
    error = INFINITY;       /* Error porcentual aproximado */
    error_abs = INFINITY;   /* Error absoluto aproximado */

    printf("%4s | %14s | %14s | %14s | %12s | %12s | %12s\n",
           "Iter", "x_i-1", "x_i", "x_nuevo", "f(x_nuevo)", "Error abs", "Error %");
    {
        int k;
        for (k = 0; k < 110; k++) putchar('-');
        putchar('\n');
    }

    /* ------------------------------------------------------------------
     * NOTA - Criterio de corte:
     * Por defecto el while corta usando 'error' (el PORCENTUAL, Ea%),
     * igual que en los metodos anteriores. Si necesitas cortar por el
     * ABSOLUTO en su lugar:
     *       while (error_abs > tol && iteracion < max_iter) {
     * OJO: 'tol' dejaria de ser porcentaje y pasa a ser una tolerancia
     * en las mismas unidades que 'x'.
     * ------------------------------------------------------------------ */
    while (error > tol && iteracion < max_iter) {
        f_x0 = f(x0);
        f_x1 = f(x1);

        /* Advertencia (analoga a "f'(xi) no cercana a 0" en Newton-Raphson):
         * aca lo que no puede ser chico es el denominador f(x1)-f(x0), que
         * es justo la pendiente aproximada de la secante. Chequeamos
         * "cercano a 0", no solo "== 0", por la misma razon de siempre:
         * dividir por casi-cero manda x_nuevo lejisimos igual que /0. */
        denominador = f_x1 - f_x0;
        if (fabs(denominador) < denom_min) {
            printf("[X] |f(x1)-f(x0)| = %.2e demasiado pequeno (x0=%.6f, x1=%.6f). No se puede continuar.\n",
                   fabs(denominador), x0, x1);
            *iteracion_out = iteracion;
            *error_out = error;
            *error_abs_out = error_abs;
            *convergio_out = 0;
            return 0.0;
        }

        x2 = x1 - f_x1 * (x1 - x0) / denominador;
        iteracion++;

        error_abs = fabs(x2 - x1);
        denominador_err = fabs(x2);
        error = (denominador_err != 0.0) ? (error_abs / denominador_err * 100.0) : error_abs;

        printf("%4d | %14.8f | %14.8f | %14.8f | %12.4e | %12.4e | %12.4e\n",
               iteracion, x0, x1, x2, f(x2), error_abs, error);

        /* Pasaje de valores para la proxima iteracion */
        x0 = x1;
        x1 = x2;
    }

    convergio = (error <= tol);

    /* Verificacion final (analoga a "f(x_nuevo) ~ 0" en Newton-Raphson):
     * chequeo de sanidad independiente del criterio de corte del while. */
    if (convergio) {
        f_final = f(x1);
        if (fabs(f_final) > 1e-6) {
            printf("[ADVERTENCIA] El error entre iteraciones bajo de tol, pero f(x) = %.4e no esta tan cerca de 0. Revisar resultado.\n",
                   f_final);
        }
    }

    *iteracion_out = iteracion;
    *error_out = error;
    *error_abs_out = error_abs;
    *convergio_out = convergio;
    return x1;
}

void calcular_errores(double raiz_aprox, double raiz_exacta) {
    double error_absoluto = fabs(raiz_exacta - raiz_aprox);
    double error_porcentual = fabs(error_absoluto / raiz_exacta) * 100.0;
    printf("Error absoluto exacto: %e\n", error_absoluto);
    printf("Error porcentual exacto: %.8f%%\n", error_porcentual);
}

int main(void) {
    /* Parametros */
    double x0 = 0.5;
    double x1 = 1.0;
    double tol = 1e-6;   /* tol en % */
    int max_iter = 100;
    double denom_min = 1e-12;

    double raiz, error, error_abs;
    int iteraciones, convergio;

    raiz = secante(x0, x1, tol, max_iter, denom_min, &iteraciones, &error, &error_abs, &convergio);

    if (convergio) {
        printf("\n[OK] Converge a raiz: %.8f en %d iteraciones.\n", raiz, iteraciones);
        printf("Error aproximado (absoluto): %e\n", error_abs);
        printf("Error aproximado (porcentual): %e\n", error);
        printf("Verificacion f(raiz) = %e\n", f(raiz));
    } else {
        printf("\n[X] No converge despues de %d iteraciones.\n", iteraciones);
    }

    /*
    {
        double raiz_exacta = 0.0;
        calcular_errores(raiz, raiz_exacta);
    }
    */

    return 0;
}
