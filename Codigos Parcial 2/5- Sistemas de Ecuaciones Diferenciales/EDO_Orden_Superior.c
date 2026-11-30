#include <stdio.h>
#include <math.h>

#define ORDEN 2            /* orden m de la EDO: 1, 2 o 3 */
#define MAX_NEQ 3
#define NEQ ORDEN
#define MAX_N 1000

/* METODO: 1 = Euler, 2 = Heun, 3 = Punto Medio, 4 = RK4 */
#define METODO 4

/* VER_DETALLE: 1 = muestra el primer paso y la convergencia; 0 = salida corta */
#define VER_DETALLE 1

/* DAR_H: 0 = el enunciado da n (pasos)  ->  h = (xf-x0)/n
1 = el enunciado da h          ->  n = (xf-x0)/h        */
#define DAR_H 1

/* Derivada de mayor orden despejada:  y^(m) = G(x, y[0], y[1], ...)
con y[0] = y,  y[1] = y',  y[2] = y''. */
double derivada_mayor(double x, const double *y)
{
	return y[0] - x;      /* y'''' = y - x */
}

/* Solucion exacta y sus derivadas (poner USAR_EXACTA 0 si no se conoce)
y[0] = y(x), y[1] = y'(x), y[2] = y''(x)  (solo se usan las primeras ORDEN) */
#define USAR_EXACTA 1
void yexacta(double x, double *y)
{
	y[0] = exp(x) + sin(x) + x;
	y[1] = exp(x) + cos(x) + 1.0;
	y[2] = exp(x) - sin(x);
	y[3] = exp(x) - cos(x);
}

/* Nombres y etiquetas se arman solos segun el orden (y, y', y'', y''', ...) */
static char nom_buf[MAX_NEQ][16], etq_buf[MAX_NEQ][24];
static const char *NOMBRE_VAR[MAX_NEQ], *ETQ_COL[MAX_NEQ];
void armar_nombres(void)
{
	int j, k;
	for (j = 0; j < MAX_NEQ; j++) {
		nom_buf[j][0] = 'y';
		for (k = 0; k < j; k++) nom_buf[j][1 + k] = '\'';
		nom_buf[j][1 + j] = '\0';
		sprintf(etq_buf[j], "y%d = %s", j + 1, nom_buf[j]);
		NOMBRE_VAR[j] = nom_buf[j];
		ETQ_COL[j] = etq_buf[j];
	}
}

/* Sistema de primer orden equivalente: y1' = y2, y2' = y3, ..., ym' = G(x, y) */
void F(double x, const double *y, double *dy)
{
	int j;
	for (j = 0; j < MAX_NEQ; j++) dy[j] = 0.0;
	for (j = 0; j < NEQ - 1; j++) dy[j] = y[j + 1];
	dy[NEQ - 1] = derivada_mayor(x, y);
}

/* Un paso del metodo desde (x, y[]) con paso h. Resultado en ynew[]. */
void paso_met(double x, const double *y, double h, double *ynew)
{
	double k1[MAX_NEQ], k2[MAX_NEQ], k3[MAX_NEQ], k4[MAX_NEQ], t[MAX_NEQ];
	int j;
	
	F(x, y, k1);
	if (METODO == 1) {                                    /* Euler */
		for (j = 0; j < NEQ; j++) ynew[j] = y[j] + h * k1[j];
	} else if (METODO == 2) {                             /* Heun */
		for (j = 0; j < NEQ; j++) t[j] = y[j] + h * k1[j];
		F(x + h, t, k2);
		for (j = 0; j < NEQ; j++) ynew[j] = y[j] + h * (k1[j] + k2[j]) / 2.0;
	} else if (METODO == 3) {                             /* Punto Medio */
		for (j = 0; j < NEQ; j++) t[j] = y[j] + h / 2.0 * k1[j];
		F(x + h / 2.0, t, k2);
		for (j = 0; j < NEQ; j++) ynew[j] = y[j] + h * k2[j];
	} else {                                              /* RK4 */
		for (j = 0; j < NEQ; j++) t[j] = y[j] + h / 2.0 * k1[j];
		F(x + h / 2.0, t, k2);
		for (j = 0; j < NEQ; j++) t[j] = y[j] + h / 2.0 * k2[j];
		F(x + h / 2.0, t, k3);
		for (j = 0; j < NEQ; j++) t[j] = y[j] + h * k3[j];
		F(x + h, t, k4);
		for (j = 0; j < NEQ; j++)
			ynew[j] = y[j] + h / 6.0 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
	}
}

/* Valor final con n pasos, sin guardar nodos (para la convergencia) */
void final_met(double x0, double xf, const double *y0, int n, double *yfin)
{
	double h = (xf - x0) / n, y[MAX_NEQ], yn[MAX_NEQ];
	int i, j;
	for (j = 0; j < NEQ; j++) y[j] = y0[j];
	for (i = 0; i < n; i++) {
		paso_met(x0 + i * h, y, h, yn);
		for (j = 0; j < NEQ; j++) y[j] = yn[j];
	}
	for (j = 0; j < NEQ; j++) yfin[j] = y[j];
}

int main(void)
{
	/* ---------------- Parametros ---------------- */
	double x0 = 0.0;           /* x inicial                          */
	double xf = 1;           /* x final                            */
	double y0[MAX_NEQ] = { 1,3,1 };   /* y(x0), y'(x0), y''(x0) */
	int    n = 20;             /* pasos (si DAR_H 0)                 */
	double h_dado = 0.1;       /* paso  (si DAR_H 1)                 */
	/* -------------------------------------------- */
	
	static double xs[MAX_N + 1];
	static double Y[MAX_N + 1][MAX_NEQ];
	double h, e, ex[MAX_NEQ], ya[MAX_NEQ], yb[MAX_NEQ];
	int i, j, k, nn;
	const char *nom_met[5] = { "", "Euler", "Heun", "Punto Medio", "RK4" };
	
	armar_nombres();
	
	if (NEQ < 1 || NEQ > MAX_NEQ || METODO < 1 || METODO > 4 || x0 >= xf) {
		printf("[X] Revisar ORDEN (1 a %d), METODO (1 a 4) y que x0 < xf.\n", MAX_NEQ);
		return 1;
	}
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
	for (j = 0; j < NEQ; j++) Y[0][j] = y0[j];
	for (i = 0; i <= n; i++) xs[i] = x0 + i * h;
	for (i = 0; i < n; i++) paso_met(xs[i], Y[i], h, Y[i + 1]);
	
	for (i = 0; i <= n; i++)
		for (j = 0; j < NEQ; j++)
			if (!(Y[i][j] == Y[i][j]) || fabs(Y[i][j]) > 1e300) {
				printf("[X] La solucion deja de ser finita en el nodo %d: probar con un h mas chico.\n", i);
				return 1;
	}
			
			printf("EDO de orden %d (como sistema de primer orden) - %s - n = %d, h = %g\n\n",
				   NEQ, nom_met[METODO], n, h);
			
			printf("SISTEMA EQUIVALENTE\n");
			for (j = 0; j < NEQ; j++)
				printf("  y%d = %s\n", j + 1, NOMBRE_VAR[j]);
			for (j = 0; j < NEQ - 1; j++)
				printf("  y%d' = y%d      (derivada de %s es %s)\n", j + 1, j + 2, NOMBRE_VAR[j], NOMBRE_VAR[j + 1]);
			printf("  y%d' = G(x", NEQ);
			for (j = 0; j < NEQ; j++) printf(", y%d", j + 1);
			printf(")      (derivada mayor despejada)\n\n");
			
#if VER_DETALLE
			printf("PRIMER PASO (x0 = %g -> x1 = %g)\n", xs[0], xs[1]);
			{
				double k1[MAX_NEQ], k2[MAX_NEQ], k3[MAX_NEQ], k4[MAX_NEQ], t[MAX_NEQ];
				F(xs[0], Y[0], k1);
				for (j = 0; j < NEQ; j++) t[j] = Y[0][j] + h * k1[j];
				if (METODO == 2) F(xs[0] + h, t, k2);
				if (METODO == 3 || METODO == 4) {
					for (j = 0; j < NEQ; j++) t[j] = Y[0][j] + h / 2.0 * k1[j];
					F(xs[0] + h / 2.0, t, k2);
				}
				if (METODO == 4) {
					for (j = 0; j < NEQ; j++) t[j] = Y[0][j] + h / 2.0 * k2[j];
					F(xs[0] + h / 2.0, t, k3);
					for (j = 0; j < NEQ; j++) t[j] = Y[0][j] + h * k3[j];
					F(xs[0] + h, t, k4);
				}
				for (j = 0; j < NEQ; j++) {
					printf("  y%d (%s): k1 = %10.6f", j + 1, NOMBRE_VAR[j], k1[j]);
					if (METODO >= 2) printf("   k2 = %10.6f", k2[j]);
					if (METODO == 4) printf("   k3 = %10.6f   k4 = %10.6f", k3[j], k4[j]);
					printf("   ->  %s(x1) = %.10f\n", NOMBRE_VAR[j], Y[1][j]);
				}
				printf("\n");
			}
#endif
			
			/* ---------------- Tabla de iteraciones ---------------- */
			printf("ITERACIONES\n");
			printf("  %3s | %6s", "i", "xi");
			for (j = 0; j < NEQ; j++) printf(" | %14s", NOMBRE_VAR[j]);
#if USAR_EXACTA
			printf(" | %14s | %14s", "y exacta", "e (y)");
#endif
			printf("\n");
			for (i = 0; i <= n; i++) {
				printf("  %3d | %6.3f", i, xs[i]);
				for (j = 0; j < NEQ; j++) printf(" | %14.10f", Y[i][j]);
#if USAR_EXACTA
				yexacta(xs[i], ex);
				printf(" | %14.10f | %+14.10f", ex[0], ex[0] - Y[i][0]);
#endif
				printf("\n");
			}
			
			/* ---------------- Resultado ---------------- */
			printf("\nRESULTADO\n");
			printf("  >>> y(%g) ~ %.10f\n", xf, Y[n][0]);
			for (j = 1; j < NEQ; j++)
				printf("      %s(%g) ~ %.10f\n", NOMBRE_VAR[j], xf, Y[n][j]);
			
			/* ---------------- Error en xf ---------------- */
#if USAR_EXACTA
			yexacta(xf, ex);
			printf("\nERROR EN xf = %g     e = exacta - aprox  (e > 0 subestima, e < 0 sobreestima)\n", xf);
			printf("  %-4s | %12s | %12s | %14s | %10s\n", "Var", "exacta", "aprox", "e", "|e| %");
			for (j = 0; j < NEQ; j++) {
				e = ex[j] - Y[n][j];
				printf("  %-4s | %12.10f | %12.10f | %+14.10f | ", NOMBRE_VAR[j], ex[j], Y[n][j], e);
				if (fabs(ex[j]) > 1e-12) printf("%9.4f%%\n", fabs(e) / fabs(ex[j]) * 100.0);
				else                     printf("%10s\n", "n/d");
			}
#endif
			
			/* ---------------- Convergencia (solo con VER_DETALLE) ---------------- */
#if VER_DETALLE
			printf("\nCONVERGENCIA EN xf (h se divide a la mitad en cada fila; maximo entre las componentes)\n");
			printf("  %7s | %11s", "n", "h");
#if USAR_EXACTA
			printf(" | %14s | %6s", "max|e|", "coc.");
#endif
			printf(" | %14s\n", "Dif");
			{
				double errprev = 0.0, erract;
				int tiene_prev = 0;
				nn = n;
				for (k = 0; k <= 5 && nn <= 1000000; k++, nn *= 2) {
					final_met(x0, xf, y0, nn, ya);
					printf("  %7d | %11.6f", nn, (xf - x0) / nn);
#if USAR_EXACTA
					yexacta(xf, ex);
					erract = 0.0;
					for (j = 0; j < NEQ; j++) if (fabs(ex[j] - ya[j]) > erract) erract = fabs(ex[j] - ya[j]);
					if (tiene_prev && erract > 1e-15) printf(" | %14.10f | %6.2f", erract, errprev / erract);
					else                              printf(" | %14.10f | %6s", erract, "-");
					errprev = erract;
#endif
					if (tiene_prev) {
						double dif = 0.0;
						for (j = 0; j < NEQ; j++) if (fabs(yb[j] - ya[j]) > dif) dif = fabs(yb[j] - ya[j]);
						printf(" | %14.10f", dif);
					} else {
						printf(" | %14s", "-");
					}
					printf("\n");
					for (j = 0; j < NEQ; j++) yb[j] = ya[j];
					tiene_prev = 1;
				}
				(void)errprev; (void)erract;
			}
			printf("  coc. ~ 2 (Euler), 4 (Heun / Punto Medio), 16 (RK4).\n");
#endif
			
			(void)h_dado; (void)e; (void)ex; (void)k; (void)nn; (void)ya; (void)yb;
			return 0;
}
