/* ============================================================================
 * METODO DE BISECCION
 *
 * Busca una raiz de f(x) en el intervalo [a,b], partiendo del supuesto de
 * que f cambia de signo entre a y b (Teorema de Bolzano). En cada paso
 * evalua el punto medio c=(a+b)/2 y descarta la mitad del intervalo que
 * no contiene la raiz.
 *
 * Version en C equivalente a Biseccion.py (misma logica, mismo criterio
 * de error y de corte, misma tabla de iteraciones).
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

/* Funcion a resolver. Definir aqui tu funcion: */
double f(double x) {
    return  0.116667*x*x*x - 1.35*x*x + 4.233333*x - 3;
}

/*
 * Metodo de biseccion.
 * Entrada:  a, b (intervalo), tol (tolerancia, en %), max_iter.
 * Salida (por puntero): iteraciones realizadas, error % final,
 *                        error absoluto final, ok (1 si el intervalo era valido).
 * Devuelve: la raiz aproximada c.
 */
double biseccion(double a, double b, double tol, int max_iter,
                  int *iteracion_out, double *error_out, double *error_abs_out, int *ok) {
    double c, c_prev, error, error_abs, denominador;
    int iteracion;

    /* Verifica que hay un cambio de signo en el intervalo */
    if (f(a) * f(b) > 0) {
        printf("La funcion no cambia de signo en el intervalo dado.\n");
        *iteracion_out = 0;
        *error_out = 0.0;
        *error_abs_out = 0.0;
        *ok = 0;
        return 0.0;
    }

    iteracion = 0;
    c = a;                  /* c_prev inicial = a (segun el apunte) */
    error = INFINITY;       /* Error porcentual aproximado (Ea%) */
    error_abs = INFINITY;   /* Error absoluto aproximado */

    /* Encabezado de la tabla */
    printf("%4s | %12s | %12s | %14s | %12s | %12s | %12s\n",
           "Iter", "a", "b", "c (raiz)", "f(c)", "Error abs", "Error %");
    {
        int k;
        for (k = 0; k < 92; k++) putchar('-');
        putchar('\n');
    }

    /* ------------------------------------------------------------------
     * NOTA - Criterio de corte:
     * Por defecto el while corta usando 'error' (el PORCENTUAL, Ea%).
     * Si en algun momento necesitas cortar por el ABSOLUTO en su lugar,
     * cambia la condicion de abajo por:
     *       while (error_abs > tol && iteracion < max_iter) {
     * OJO: si haces ese cambio, 'tol' deja de ser un porcentaje y pasa a
     * ser una tolerancia en las mismas unidades que 'x' (ej: 0.0001),
     * asi que probablemente tambien tengas que ajustar el valor de tol.
     * ------------------------------------------------------------------ */
    while (error > tol && iteracion < max_iter) {
        c_prev = c;
        c = (a + b) / 2.0;
        iteracion++;

        /* Error absoluto aproximado (entre esta iteracion y la anterior) */
        error_abs = fabs(c - c_prev);

        /* Error relativo porcentual aproximado (Ea%) = |cn - cv| / |cn| * 100
         * (formula del apunte). Si c == 0 el denominador se anula: se usa el
         * error absoluto como respaldo para no dividir por cero. */
        denominador = fabs(c);
        if (denominador != 0.0) {
            error = error_abs / denominador * 100.0;
        } else {
            error = error_abs;
        }

        /* Fila de la tabla para esta iteracion */
        printf("%4d | %12.6f | %12.6f | %14.8f | %12.4e | %12.4e | %12.4e\n",
               iteracion, a, b, c, f(c), error_abs, error);

        /* Verifica si la raiz exacta fue encontrada (opcional) */
        if (f(c) == 0.0) break;

        /* Actualiza los limites del intervalo */
        if (f(a) * f(c) < 0) {
            b = c;
        } else {
            a = c;
        }
    }

    *iteracion_out = iteracion;
    *error_out = error;
    *error_abs_out = error_abs;
    *ok = 1;
    return c;
}

void calcular_errores(double raiz_aprox, double raiz_exacta) {
    double error_absoluto = fabs(raiz_exacta - raiz_aprox);
    double error_porcentual = fabs(error_absoluto / raiz_exacta) * 100.0;
    printf("Error absoluto exacto: %e\n", error_absoluto);
    printf("Error porcentual exacto: %.8f%%\n", error_porcentual);
}

int main(void) {
    /* Valores iniciales */
    double a = 3;
    double b = 4;
    /* OJO: 'error' se calcula en PORCENTAJE (Ea%), asi que tol tambien va en %.
     *   tol = 1     -> 1 %
     *   tol = 0.01  -> 0.01 %   (es lo que estaba puesto) */
    double tol = 0.1;
    int max_iter = 100;

    double raiz, error, error_abs;
    int iteracion, ok;

    /* Llamada a la funcion de biseccion */
    raiz = biseccion(a, b, tol, max_iter, &iteracion, &error, &error_abs, &ok);

    /* Imprime el resultado final */
    if (ok) {
        if (error <= tol || f(raiz) == 0.0) {
            printf("\n[OK] Converge a raiz: %.10f en %d iteraciones.\n", raiz, iteracion);
        } else {
            printf("\n[X] No converge despues de %d iteraciones (tolerancia no alcanzada). Ultima aproximacion: %.10f\n",
                   iteracion, raiz);
        }
        printf("Error aproximado (absoluto): %e\n", error_abs);
        printf("Error aproximado (porcentual): %e\n", error);
        printf("Verificacion f(raiz) = %e\n", f(raiz));

        /* Si tenes la raiz exacta, descomenta y completa esto:
        {
            double raiz_exacta = 0.0;
            calcular_errores(raiz, raiz_exacta);
        }
        */
    }

    return 0;
}
