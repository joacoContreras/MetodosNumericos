/* ============================================================================
 * METODO DE FALSA POSICION (REGLA FALSA)
 *
 * Similar a biseccion (parte de un intervalo [a,b] donde f cambia de
 * signo), pero en vez de partir siempre por la mitad, usa la recta
 * secante entre (a,f(a)) y (b,f(b)) para estimar un punto c mas cercano
 * a la raiz real. Suele converger mas rapido que biseccion, pero un
 * extremo puede quedar "pegado" (convergencia unilateral).
 *
 * Version en C equivalente a FalsaPosicion.py.
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

/* Funcion a resolver. Definir aqui tu funcion: */
double f(double x) {
    return 2.122949*x*x -0.206982*x -0.952854;
}

/*
 * Metodo de regla falsa (falsa posicion).
 * Entrada:  a, b (intervalo), tol (tolerancia, en %), max_iter.
 * Salida (por puntero): iteraciones realizadas, error % final,
 *                        error absoluto final, ok (1 si el intervalo era valido).
 * Devuelve: la raiz aproximada c.
 */
double regla_falsa(double a, double b, double tol, int max_iter,
                    int *iteracion_out, double *error_out, double *error_abs_out, int *ok) {
    double c, c_prev, fa, fb, error, error_abs, denominador;
    int iteracion;

    if (f(a) * f(b) > 0) {
        printf("La funcion no cambia de signo en el intervalo dado para el metodo de regla falsa.\n");
        *iteracion_out = 0;
        *error_out = 0.0;
        *error_abs_out = 0.0;
        *ok = 0;
        return 0.0;
    }

    iteracion = 0;
    c = a;
    error = INFINITY;       /* Error porcentual aproximado (Ea%) */
    error_abs = INFINITY;   /* Error absoluto aproximado */

    printf("%4s | %12s | %12s | %14s | %12s | %12s | %12s\n",
           "Iter", "a", "b", "c (raiz)", "f(c)", "Error abs", "Error %");
    {
        int k;
        for (k = 0; k < 92; k++) putchar('-');
        putchar('\n');
    }

    /* ------------------------------------------------------------------
     * NOTA - Criterio de corte:
     * Por defecto el while corta usando 'error' (el PORCENTUAL, Ea%),
     * igual que en biseccion. Si necesitas cortar por el ABSOLUTO:
     *       while (error_abs > tol && iteracion < max_iter) {
     * OJO: 'tol' dejaria de ser porcentaje y pasa a ser una tolerancia
     * en las mismas unidades que 'x'.
     *
     * max_iter sigue siendo imprescindible aca: en regla falsa un extremo
     * puede quedar fijo (convergencia unilateral) y el error estancarse
     * sin bajar de tol, dejando el while girando para siempre.
     * ------------------------------------------------------------------ */
    while (error > tol && iteracion < max_iter) {
        c_prev = c;
        fa = f(a);
        fb = f(b);
        c = (a * fb - b * fa) / (fb - fa);
        iteracion++;

        /* Error aproximado (apunte): |cn - cv| / |cn| * 100, con cv = a en la
         * 1era iteracion. Si c == 0 se usa el error absoluto como respaldo. */
        error_abs = fabs(c - c_prev);
        denominador = fabs(c);
        if (denominador != 0.0) {
            error = error_abs / denominador * 100.0;
        } else {
            error = error_abs;
        }
        printf("%4d | %12.6f | %12.6f | %14.8f | %12.4e | %12.4e | %12.4e\n",
               iteracion, a, b, c, f(c), error_abs, error);

        if (f(c) * f(a) < 0) {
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
    double a = 0.6;
    double b = 1.3;
    double tol = 1e-8;  /* tol en % -- OJO: antes era 1e-8 pero como fraccion (sin %),
                         * asi que ahora que 'error' va multiplicado por 100, el
                         * equivalente aproximado es 1e-6 en porcentaje. */
    int max_iter = 100;

    double raiz_regla_falsa, error, error_abs;
    int iteraciones_regla_falsa, ok;

    raiz_regla_falsa = regla_falsa(a, b, tol, max_iter,
                                    &iteraciones_regla_falsa, &error, &error_abs, &ok);

    if (ok) {
        if (error <= tol || f(raiz_regla_falsa) == 0.0) {
            printf("\n[OK] Converge a raiz: %.8f en %d iteraciones.\n", raiz_regla_falsa, iteraciones_regla_falsa);
        } else {
            printf("\n[X] No converge despues de %d iteraciones (tolerancia no alcanzada). Ultima aproximacion: %.8f\n",
                   iteraciones_regla_falsa, raiz_regla_falsa);
        }
        printf("Error aproximado (absoluto): %e\n", error_abs);
        printf("Error aproximado (porcentual): %e\n", error);
        printf("Verificacion f(raiz) = %e\n", f(raiz_regla_falsa));
    }

    
    {
        double raiz_exacta =  0.7204715004;
        calcular_errores(raiz_regla_falsa, raiz_exacta);
    }
    

    return 0;
}
