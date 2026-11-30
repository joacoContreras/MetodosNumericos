#include <stdio.h>
#include <math.h>

/* RUNGE-KUTTA DE ORDEN 4 (EDO de primer orden)   -   gcc runge_kutta4.c -o runge_kutta4 -lm
y(i+1) = yi + h/6 * (k1 + 2*k2 + 2*k3 + k4)
k1 = f(xi, yi)
k2 = f(xi + h/2, yi + h/2*k1)
k3 = f(xi + h/2, yi + h/2*k2)
k4 = f(xi + h,   yi + h*k3)                                                  */

#define VER_DETALLE 1     /* 0 = salida corta;  1 = agrega k1..k4 de cada paso */

double f(double x, double y)
{
	return (x * exp(x * x)) / y;
}

/* Solucion exacta (para el error). Poner USAR_EXACTA en 0 si no se conoce. */
#define USAR_EXACTA 1
double yexacta(double x)
{
	return exp(x * x / 2.0);
}

/* ============================================================================
NO TOCAR DE ACA PARA ABAJO (salvo los parametros de main)
============================================================================ */
#define MAX_N 1000

int es_finito(double v)
{
	return (v == v) && (fabs(v) < 1e300);
}

int main(void)
{
	/* ---------------- Parametros ---------------- */
	double x0 = 0.0;        /* x inicial               */
	double xf = 1.0;        /* x final                 */
	double y0 = 1.0;        /* dato inicial y(x0)      */
	double h  = 0.1;        /* paso h (n = (xf-x0)/h)  */
	/* -------------------------------------------- */
	
	static double xs[MAX_N + 1], ys[MAX_N + 1];
	static double K1[MAX_N], K2[MAX_N], K3[MAX_N], K4[MAX_N];
	int n, i;
	double yex, e;
	
	if (!es_finito(h) || h <= 0.0 || x0 >= xf) {
		printf("[X] Datos invalidos (h > 0 y x0 < xf).\n");
		return 1;
	}
	n = (int)floor((xf - x0) / h + 0.5);
	if (n < 1 || n > MAX_N || fabs(n * h - (xf - x0)) > 1e-9 * (1.0 + fabs(xf - x0))) {
		printf("[X] h = %g no divide exacto a [%g, %g] (o n fuera de rango).\n", h, x0, xf);
		return 1;
	}
	
	xs[0] = x0;
	ys[0] = y0;
	for (i = 0; i < n; i++) {
		K1[i] = f(xs[i], ys[i]);
		K2[i] = f(xs[i] + h / 2.0, ys[i] + h / 2.0 * K1[i]);
		K3[i] = f(xs[i] + h / 2.0, ys[i] + h / 2.0 * K2[i]);
		K4[i] = f(xs[i] + h,       ys[i] + h * K3[i]);
		ys[i + 1] = ys[i] + h / 6.0 * (K1[i] + 2.0 * K2[i] + 2.0 * K3[i] + K4[i]);
		xs[i + 1] = x0 + (i + 1) * h;
		if (!es_finito(ys[i + 1])) {
			printf("[X] La solucion deja de ser finita en x = %g.\n", xs[i + 1]);
			return 1;
		}
	}
	
	printf("==============================================================================\n");
	printf("RUNGE-KUTTA 4\n");
	printf("==============================================================================\n");
	printf("DATOS: y(%g) = %g,  [%g, %g],  h = %g,  n = %d\n", x0, y0, x0, xf, h, n);
	
#if VER_DETALLE
	printf("\nPASOS (k1..k4)\n");
	printf("  %3s | %6s | %12s | %12s | %12s | %12s\n", "i", "xi", "k1", "k2", "k3", "k4");
	printf("  ------------------------------------------------------------------------------\n");
	for (i = 0; i < n; i++)
		printf("  %3d | %6.2f | %12.6f | %12.6f | %12.6f | %12.6f\n", i, xs[i], K1[i], K2[i], K3[i], K4[i]);
#endif
	
	printf("\nITERACIONES\n");
	printf("  %3s | %6s | %14s", "i", "xi", "yi");
#if USAR_EXACTA
	printf(" | %14s | %14s", "y exacta", "e=exacta-yi");
#endif
	printf("\n  ------------------------------------------------------------------------------\n");
	for (i = 0; i <= n; i++) {
		printf("  %3d | %6.2f | %14.10f", i, xs[i], ys[i]);
#if USAR_EXACTA
		yex = yexacta(xs[i]);
		printf(" | %14.10f | %+14.10f", yex, yex - ys[i]);
#endif
		printf("\n");
	}
	
	printf("\n==============================================================================\n");
	printf("RESULTADO\n");
	printf("==============================================================================\n");
#if USAR_EXACTA
	yex = yexacta(xf);
	e = yex - ys[n];
	printf("  >>> y(%g) ~ %.10f   exacta = %.10f   e = %+.10f   |e| = %.10f\n",
		   xf, ys[n], yex, e, fabs(e));
#else
	printf("  >>> y(%g) ~ %.10f\n", xf, ys[n]);
	(void)yex; (void)e;
#endif
	return 0;
}
