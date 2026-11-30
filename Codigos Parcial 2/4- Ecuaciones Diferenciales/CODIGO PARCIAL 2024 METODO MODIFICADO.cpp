#include <stdio.h>
#include <math.h>

/* y(i+1) = y(i) + h*( 2*f(xi,yi) - f(x(i-1),y(i-1)) ),  y1 por Euler */

/* VER_DETALLE: 1 = muestra el calculo del paso de arranque y del primer paso del metodo; 0 = salida corta */
#define VER_DETALLE 0

/* DAR_H: 0 = el enunciado da n (pasos)  ->  h = (xf-x0)/n
1 = el enunciado da h          ->  n = (xf-x0)/h        */
#define DAR_H 1

#define MAX_N 10000
#define MAX_PEDIDOS 10      /* maximo de puntos pedidos */

/* Ecuacion: y' = f(x, y) */
double f(double x, double y)
{
	return x * exp(x * x) / y;
}

/* Solucion exacta (poner USAR_EXACTA 0 si no se conoce) */
#define USAR_EXACTA 1
double yexacta(double x)
{
	return exp(x * x / 2.0);
}

int main(void)
{
	/* ---------------- Parametros ---------------- */
	double x0 = 0.0;           /* x inicial               */
	double xf = 1.0;           /* x final                 */
	double y0 = 1.0;           /* y(x0)                   */
	int    n = 10;             /* pasos (si DAR_H 0)      */
	double h_dado = 0.1;       /* paso  (si DAR_H 1)      */
	
	/* Puntos donde se pide el valor y el error (cambiar la cantidad y los x) */
	double x_pedidos[MAX_PEDIDOS] = { 0.5, 0.7 , 1.0  };
	int    n_pedidos = 3;      /* cuantos de x_pedidos se usan (maximo MAX_PEDIDOS) */
	/* -------------------------------------------- */
	
	static double xs[MAX_N + 1], ys[MAX_N + 1];
	double h, ex, e;
	int i, k, idx;
	double r;
	
	if (x0 >= xf) { printf("[X] Se requiere x0 < xf.\n"); return 1; }
#if DAR_H
	if (h_dado <= 0.0) { printf("[X] h_dado debe ser > 0.\n"); return 1; }
	n = (int)floor((xf - x0) / h_dado + 0.5);
	if (fabs(n * h_dado - (xf - x0)) > 1e-9)
		printf("[WARNING] h = %g no divide justo al intervalo: se usa n = %d (h = %g).\n",
			   h_dado, n, (xf - x0) / n);
#endif
	if (n < 1 || n > MAX_N) { printf("[X] n debe estar entre 1 y %d (n = %d).\n", MAX_N, n); return 1; }
	h = (xf - x0) / n;
	
	/* ---------------- Calculo ---------------- */
	for (i = 0; i <= n; i++) xs[i] = x0 + i * h;
	ys[0] = y0;
	ys[1] = ys[0] + h * f(xs[0], ys[0]);                       /* arranque: Euler */
	for (i = 1; i < n; i++)                                    /* metodo de dos pasos */
		ys[i + 1] = ys[i] + h * (2.0 * f(xs[i], ys[i]) - f(xs[i - 1], ys[i - 1]));
	
	for (i = 0; i <= n; i++)
		if (!(ys[i] == ys[i]) || fabs(ys[i]) > 1e300) {
			printf("[X] La solucion deja de ser finita en el nodo %d: probar con un h mas chico.\n", i);
			return 1;
	}
		
		printf("Metodo de dos pasos - n = %d, h = %g\n\n", n, h);
		
#if VER_DETALLE
		printf("ARRANQUE (Euler):  y1 = y0 + h*f(x0,y0) = %.6f + %g*(%.6f) = %.6f\n",
			   ys[0], h, f(xs[0], ys[0]), ys[1]);
		if (n >= 2)
			printf("PRIMER PASO:       y2 = y1 + h*(2*f(x1,y1) - f(x0,y0)) = %.6f + %g*(2*%.6f - %.6f) = %.6f\n\n",
				   ys[1], h, f(xs[1], ys[1]), f(xs[0], ys[0]), ys[2]);
#endif
		
		/* ---------------- Tabla de iteraciones ---------------- */
		printf("ITERACIONES\n");
		printf("  %3s | %8s | %12s", "i", "xi", "yi");
#if USAR_EXACTA
		printf(" | %12s | %12s | %11s", "exacta", "e = ex - ap", "|e|");
#endif
		printf("\n");
		for (i = 0; i <= n; i++) {
			printf("  %3d | %8.4f | %12.6f", i, xs[i], ys[i]);
#if USAR_EXACTA
			ex = yexacta(xs[i]);
			e = ex - ys[i];
			printf(" | %12.6f | %+12.6f | %11.6f", ex, e, fabs(e));
#endif
			printf("\n");
		}
		
		/* ---------------- Puntos pedidos ---------------- */
		printf("\nPUNTOS PEDIDOS\n");
		if (n_pedidos < 1 || n_pedidos > MAX_PEDIDOS) {
			printf("  [X] n_pedidos debe estar entre 1 y %d.\n", MAX_PEDIDOS);
		} else {
			printf("  %-8s | %12s", "x", "aprox");
#if USAR_EXACTA
			printf(" | %12s | %12s | %10s", "exacta", "|e|", "|e| %");
#endif
			printf("\n");
			for (k = 0; k < n_pedidos; k++) {
				r = (x_pedidos[k] - x0) / h;                 /* posicion del punto en la malla */
				idx = (int)floor(r + 0.5);                   /* nodo mas cercano */
				if (idx < 0 || idx > n || fabs(r - idx) > 1e-6) {
					printf("  %-8g | [!] x = %g no es un nodo de la malla (nodos: x0 + i*h, con h = %g, entre %g y %g)\n",
						   x_pedidos[k], x_pedidos[k], h, x0, xf);
					continue;
				}
				printf("  %-8g | %12.6f", xs[idx], ys[idx]);
#if USAR_EXACTA
				ex = yexacta(xs[idx]);
				e = ex - ys[idx];
				printf(" | %12.6f | %12.6f | %9.4f%%", ex, fabs(e), (fabs(ex) > 1e-12) ? fabs(e) / fabs(ex) * 100.0 : 0.0);
#endif
				printf("\n");
			}
#if USAR_EXACTA
			printf("  (e = exacta - aprox:  e > 0 subestima,  e < 0 sobreestima; en la tabla ITERACIONES esta con signo)\n");
#endif
		}
		
		(void)h_dado; (void)e; (void)ex;
		return 0;
}
