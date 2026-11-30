#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#define MAX_NODOS 100
#define TOL_NODOS 1e-12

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

/* Evita imprimir "-0.0000" cuando |valor| < 5e-5 (solo para mostrar con %.4f) */
double lim4(double v)
{
	return (fabs(v) < 5e-5) ? 0.0 : v;
}

/* ----------------------------------------------------------------------------
Construye las pendientes m[k]. npuntos = n+1 (cantidad de nodos).
Devuelve 1 si pudo construir, 0 si hubo un problema duro.
Reordena los nodos por xi si vienen desordenados (con warning).
---------------------------------------------------------------------------- */
int construir_spline_lineal(int npuntos, double xi[], double yi[], double m[])
{
	int i, j, k;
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
		for (i = 0; i < npuntos - 1; i++) {          /* burbuja sobre los pares (xi, yi) */
			for (j = 0; j < npuntos - 1 - i; j++) {
				if (xi[j] > xi[j + 1]) {
					aux = xi[j]; xi[j] = xi[j + 1]; xi[j + 1] = aux;
					aux = yi[j]; yi[j] = yi[j + 1]; yi[j + 1] = aux;
				}
			}
		}
	}
	
	/* Nodos repetidos: problema DURO (dividiria por cero al calcular mk) */
	for (i = 0; i < npuntos - 1; i++) {
		if (fabs(xi[i + 1] - xi[i]) < TOL_NODOS) {
			printf("[X] Hay nodos xi repetidos (x%d = x%d = %g). No se puede calcular la pendiente.\n",
				   i, i + 1, xi[i]);
			return 0;
		}
	}
	
	for (k = 0; k < npuntos - 1; k++)
		m[k] = (yi[k + 1] - yi[k]) / (xi[k + 1] - xi[k]);
	
	return 1;
}

/* ----------------------------------------------------------------------------
Evalua el spline en x_hat. n = cantidad de subintervalos (npuntos - 1).
Devuelve S(x_hat); en *k_out el subintervalo usado y en *extrapola 1 si
x_hat esta fuera de [x0, xn].
---------------------------------------------------------------------------- */
double evaluar_spline_lineal(int n, double xi[], double yi[], double m[],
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
		/* x_hat fuera de [x0, xn]: se EXTRAPOLA prolongando la recta del tramo extremo */
		*extrapola = 1;
		k = (x_hat < xi[0]) ? 0 : n - 1;
	}
	
	*k_out = k;
	
	/* Paso II: evaluar fk(x_hat) */
	return yi[k] + m[k] * (x_hat - xi[k]);
}

void mostrar_tabla(int n, double xi[], double yi[], double m[])
{
	int k;
	double salto;
	
	printf("==============================================================================\n");
	printf("SPLINE LINEAL: UNA RECTA POR SUBINTERVALO\n");
	printf("==============================================================================\n");
	printf("%3s | %17s | %10s | fk(x) = yk + mk*(x - xk)\n", "k", "[xk, xk+1]", "mk");
	printf("------------------------------------------------------------------------------\n");
	for (k = 0; k < n; k++) {
		printf("%3d | [%7.3f,%7.3f] | %10.4f | %.4f %c %.4f*(x - %.4f)\n",
			   k, xi[k], xi[k + 1], lim4(m[k]), yi[k], (m[k] >= 0) ? '+' : '-', fabs(m[k]), xi[k]);
	}
	
	/* Salto de pendiente en cada nodo interior (los "picos" de la desventaja) */
	if (n > 1) {
		printf("\nSalto de pendiente en los nodos interiores (mk - mk-1):\n");
		for (k = 1; k < n; k++) {
			salto = m[k] - m[k - 1];
			printf("  nodo x%d = %.4f: %+.4f%s\n", k, xi[k], lim4(salto),
				   (fabs(salto) < 1e-12) ? "" : "  <- pico (f' discontinua)");
		}
	}
}

int main(void)
{
	/* ---------------- Parametros ---------------- */
	int npuntos = 4;                                   /* cantidad de nodos (n+1) */
	double xi[MAX_NODOS] = {0,2,3,7};
	double yi[MAX_NODOS] = {1,5,2,10};
	int nhats = 2;      /* cantidad de puntos que necesito (tiene que tener la misma cantidad que x_hats) */
	double x_hats[MAX_NODOS] = {5.0, 1.0};
	/* -------------------------------------------- */
	
	double m[MAX_NODOS];
	double y_hat, y_ver;
	int n, k, h, extrapola, pasa;
	
	if (nhats < 0 || nhats > MAX_NODOS) {
		printf("[X] nhats debe estar entre 0 y MAX_NODOS = %d (nhats = %d).\n", MAX_NODOS, nhats);
		return 1;
	}
	if (!construir_spline_lineal(npuntos, xi, yi, m)) {
		printf("[X] No se pudo construir el spline.\n");
		return 1;
	}
	n = npuntos - 1;   /* subintervalos */
	
	mostrar_tabla(n, xi, yi, m);
	
	/* Verificacion: cada recta debe pasar por su nodo derecho */
	pasa = 1;
	for (k = 0; k < n; k++) {
		y_ver = yi[k] + m[k] * (xi[k + 1] - xi[k]);
		if (fabs(y_ver - yi[k + 1]) > 1e-10) pasa = 0;
	}
	printf("\nVerificacion (cada fk pasa por sus nodos): %s\n", pasa ? "[OK]" : "[X] NO pasa por los nodos");
	
	printf("\n==============================================================================\n");
	printf("INTERPOLACION\n");
	printf("==============================================================================\n");
	for (h = 0; h < nhats; h++) {
		y_hat = evaluar_spline_lineal(n, xi, yi, m, x_hats[h], &k, &extrapola);
		
		printf("\nDATO: x = %g   -> se busca f(%g)\n", x_hats[h], x_hats[h]);
		printf("------------------------------------------------------------------------------\n");
		if (extrapola)
			printf("  [WARNING] x = %g esta fuera de [%g, %g]: es EXTRAPOLACION, pierde precision.\n",
				   x_hats[h], xi[0], xi[npuntos - 1]);
		printf("  Subintervalo : k = %d  ->  [%g, %g]\n", k, xi[k], xi[k + 1]);
		printf("  Recta usada  : f%d(x) = %.4f %c %.4f*(x - %.4f)\n",
			   k, yi[k], (m[k] >= 0) ? '+' : '-', fabs(m[k]), xi[k]);
		printf("  Calculo      : f%d(%g) = %.4f %c %.4f*(%g - %.4f)\n",
			   k, x_hats[h], yi[k], (m[k] >= 0) ? '+' : '-', fabs(m[k]), x_hats[h], xi[k]);
		printf("  >>> RESULTADO: f(%g) = %.10f\n", x_hats[h], y_hat);
#if USAR_F_REAL
		printf("  Valor real   : f(%g) = %.10f\n", x_hats[h], f_real(x_hats[h]));
		calcular_errores(y_hat, f_real(x_hats[h]));
#endif
	}
	
	return 0;
}
