#include <stdio.h>
#include <math.h>

#define N_PUNTOS 4

#define VER_DETALLE 1   /* 0 = salida corta (resultado y error);  1 = agrega pasos, tabla de nodos y pesos */

/* ============================================================================
FUNCION DEL EJERCICIO  (cambiar f, y si se quiere primitiva y f^(2n), juntas)

Ejemplo 1 del apunte (el que esta activo):  integral de -1 a 1 de e^x dx
a = -1, b = 1;  f = exp(x);  primitiva = exp(x);  fder = exp(x)
-> exacta 2.3504, Gauss 2 puntos 2.3427
Ejemplo 2 del apunte:  integral de 0 a 0.5 de 2x^3 dx   (da exacto: 0.03125)
a = 0, b = 0.5;  f = 2*x*x*x;  primitiva = x*x*x*x/2;  fder = 0
Los limites a y b se cambian en main (bloque Parametros).
============================================================================ */

double f(double x)
{
	return exp(sqrt(1.0 + x)) * (4.0 * x / (1.0 + 2.0 * x * x) + log(1.0 + 2.0 * x * x) / (2.0 * sqrt(1.0 + x)));
}

/* Opcional: primitiva F(x) (con F' = f) para conocer la integral EXACTA
y calcular el error exacto. Poner USAR_I_EXAen yTA en 0 si no se conoce. */
#define USAR_I_EXACTA 1
double primitiva(double x)
{
	return exp(sqrt(1+x))*log(1+2*x*x);
}

/* Opcional: DERIVADA de f para el ERROR TEORICO. Se usa en e = Kn*(b-a)^(2n+1)*f^(2n).
Poner USAR_FDER en 0 si no se quiere o no se sabe derivar.

Hay que escribir la derivada de orden 2n de f, con n = N_PUNTOS (cantidad de puntos):

N_PUNTOS | derivada a poner en fder()
---------+----------------------------------
2     | 4ta derivada   f''''
3     | 6ta derivada   f^(6)
4     | 8va derivada   f^(8)
5     | 10ma derivada  f^(10)
6     | 12va derivada  f^(12)

Ejemplos:  f = e^x     -> fder = exp(x)   (todas las derivadas son iguales)
f = x^3     -> fder = 0.0      (polinomio de grado <= 2n-1: la derivada se anula)
f = sin(x)  -> 2 pts: sin(x) | 3 pts: -sin(x) | 4 pts: sin(x) | ...
Si fder = 0.0 el metodo da el valor EXACTO. */
#define USAR_FDER 0
double fder(double x)
{
	(void)x;
	return 0;       /* poner aca la derivada de orden 2n de f (solo si USAR_FDER = 1) */
}

/* Tabla de Gauss-Legendre: pesos ci y argumentos xi en [-1, 1], de menor a mayor xi.
Se indexa por la cantidad de puntos n (filas 2 a 6). No se toca. */
static const double TAB_C[7][6] = {
	{ 0 },
{ 0 },
	{ 1.0, 1.0 },
{ 0.5555556, 0.8888889, 0.5555556 },
	{ 0.3478548, 0.6521452, 0.6521452, 0.3478548 },
{ 0.2369269, 0.4786287, 0.5688889, 0.4786287, 0.2369269 },
	{ 0.1713245, 0.3607616, 0.4679139, 0.4679139, 0.3607616, 0.1713245 }
};

static const double TAB_X[7][6] = {
	{ 0 },
{ 0 },
	{ -0.577350269, 0.577350269 },
{ -0.774596669, 0.0, 0.774596669 },
	{ -0.861136312, -0.339981044, 0.339981044, 0.861136312 },
{ -0.906179846, -0.538469310, 0.0, 0.538469310, 0.906179846 },
	{ -0.932469514, -0.661209386, -0.238619186, 0.238619186, 0.661209386, 0.932469514 }
};

/* ----------------------------------------------------------------------------
Parametros del calculo
---------------------------------------------------------------------------- */
#define N_MUESTRAS 1000      /* puntos para muestrear f^(2n) en [a, b]       */
#define TOL_CERO   1e-12     /* "es cero" para comparaciones                 */
#define TOL_TABLA  1e-6      /* error por debajo de la precision de la tabla */
#define ERROR_ALTO 1.0       /* % de error a partir del cual se avisa        */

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

/* n! como double (n <= 12 de sobra) */
double factorial(int n)
{
	double r = 1.0;
	int i;
	for (i = 2; i <= n; i++) r *= i;
	return r;
}

/* Kn = (n!)^4 / ( (2n+1) * ((2n)!)^3 )   (n = cantidad de puntos) */
double coef_error(int n)
{
	return pow(factorial(n), 4) / ((2.0 * n + 1.0) * pow(factorial(2 * n), 3));
}

/* ----------------------------------------------------------------------------
Gauss-Legendre de n puntos sobre [a, b]: pasos 1 a 5 del resumen.
Llena t[] (argumentos), w[] (pesos), ft[] (f en cada t) y devuelve en *I la
integral. Devuelve 1 si pudo calcular, o 0 si f no es finita en algun punto
(en *i_malo queda el indice de ese punto).
---------------------------------------------------------------------------- */
int gauss_legendre(int n, double a, double b, double t[], double w[], double ft[],
				   double *centro, double *mitad, double *I, int *i_malo)
{
	int i;
	double suma = 0.0;
	
	*centro = (a + b) / 2.0;                     /* paso 1 */
	*mitad = (b - a) / 2.0;
	for (i = 0; i < n; i++) {
		t[i] = *centro + TAB_X[n][i] * (*mitad); /* paso 2 */
		w[i] = TAB_C[n][i] * (*mitad);           /* paso 3 */
		ft[i] = f(t[i]);                         /* paso 4 */
		if (!es_finito(ft[i])) {
			*i_malo = i;
			return 0;
		}
		suma += w[i] * ft[i];                    /* paso 5 */
	}
	*I = suma;
	return 1;
}

int main(void)
{
	/* ---------------- Parametros ---------------- */
	double a = 0;     /* limite inferior de integracion */
	double b = 1;      /* limite superior de integracion */
	/* -------------------------------------------- */
	
	const int n = N_PUNTOS;
	double t[6], w[6], ft[6];
	double centro, mitad, I_aprox, sum_c, sum_w;
	double I_exacta, e_signado, e_abs, e_porc;
	double fdmin, fdmax, fdabs, xs, v, K, potencia, cota, e_teorico;
	int i, i_malo, fd_ok;
	
	/* ---------------- Validaciones ---------------- */
	if (n < 2 || n > 6) {
		printf("[X] N_PUNTOS debe estar entre 2 y 6 (la tabla trae esos casos). N_PUNTOS = %d.\n", n);
		return 1;
	}
	if (!es_finito(a) || !es_finito(b)) {
		printf("[X] Los limites de integracion deben ser numeros finitos.\n");
		return 1;
	}
	if (a >= b) {
		printf("[X] Se requiere a < b (a = %g, b = %g).\n", a, b);
		return 1;
	}
	if (!gauss_legendre(n, a, b, t, w, ft, &centro, &mitad, &I_aprox, &i_malo)) {
		printf("[X] f no esta definida o no es finita en el punto t%d = %g: f = %g.\n", i_malo, t[i_malo], ft[i_malo]);
		return 1;
	}
	sum_c = 0.0;
	sum_w = 0.0;
	for (i = 0; i < n; i++) {
		sum_c += TAB_C[n][i];
		sum_w += w[i];
	}
	
	/* ---------------- Datos ---------------- */
	printf("==============================================================================\n");
	printf("CUADRATURA DE GAUSS-LEGENDRE DE %d PUNTOS\n", n);
	printf("==============================================================================\n");
	printf("DATOS\n");
	printf("  Integral      : de a = %g hasta b = %g\n", a, b);
	printf("  Puntos        : n = %d   (exacta para polinomios de grado <= %d)\n", n, 2 * n - 1);
	
	/* ---------------- Pasos ---------------- */
#if VER_DETALLE
	printf("  Pesos y nodos : de la tabla (pesos con 7 decimales, nodos con 9)\n");
	printf("\n==============================================================================\n");
	printf("CALCULO\n");
	printf("==============================================================================\n");
	printf("  Paso 1: centro = (a + b) / 2 = %g        mitad = (b - a) / 2 = %g\n", lim(centro), mitad);
	if (fabs(a + 1.0) < TOL_CERO && fabs(b - 1.0) < TOL_CERO)
		printf("          (a = -1 y b = 1: centro = 0 y mitad = 1, se usa la tabla tal cual)\n");
	printf("  Paso 2: ti = centro + xi * mitad        (xi de la tabla)\n");
	printf("  Paso 3: wi = ci * mitad                 (ci de la tabla)\n");
	printf("  Paso 4: se evalua f(ti)\n");
	printf("  Paso 5: I ~ suma de wi * f(ti)\n\n");
	printf("  %3s | %13s | %10s | %13s | %12s | %14s | %14s\n",
		   "i", "xi (tabla)", "ci (tabla)", "ti", "wi", "f(ti)", "wi * f(ti)");
	printf("  ------------------------------------------------------------------------------------------------\n");
	for (i = 0; i < n; i++)
		printf("  %3d | %13.9f | %10.7f | %13.9f | %12.7f | %14.6f | %14.6f\n",
			   i, TAB_X[n][i], TAB_C[n][i], lim(t[i]), w[i], lim6(ft[i]), lim6(w[i] * ft[i]));
	printf("  ------------------------------------------------------------------------------------------------\n");
	printf("  %3s | %13s | %10.7f | %13s | %12.7f | %14s | %14.6f   <- sumas\n",
		   "", "", sum_c, "", sum_w, "", lim6(I_aprox));
	printf("\n  Formula   : I ~ w0*f(t0) + ... + w%d*f(t%d)\n", n - 1, n - 1);
#else
	(void)sum_c; (void)sum_w;
#endif
	
	/* ---------------- Resultado ---------------- */
	printf("\n  >>> RESULTADO: I ~ %.10f      (Gauss de %d puntos)\n", I_aprox, n);
	
	/* ---------------- Error exacto ---------------- */
	printf("\n==============================================================================\n");
	printf("ERROR\n");
	printf("==============================================================================\n");
	
#if USAR_I_EXACTA
	I_exacta = primitiva(b) - primitiva(a);
	e_signado = I_exacta - I_aprox;     /* e = I_exacta - I_aprox */
	e_abs = fabs(e_signado);
	
	printf("Error exacto (se conoce la integral exacta):\n");
	printf("  Integral exacta         : I_exacta = %.10f\n", I_exacta);
	printf("  Integral aproximada     : I_aprox  = %.10f\n", I_aprox);
	printf("  e = I_exacta - I_aprox  : %+.10f   (|e| = %.10f)\n", e_signado, e_abs);
	if (fabs(I_exacta) > TOL_CERO) {
		e_porc = e_abs / fabs(I_exacta) * 100.0;
		printf("  Error porcentual        : %.4f%%\n", e_porc);
		if (e_porc > ERROR_ALTO)
			printf("  [WARNING] Error mayor a %g%%: conviene dividir [a, b] en subintervalos o usar mas puntos.\n", ERROR_ALTO);
	} else {
		printf("  Error porcentual        : n/d (la integral exacta es 0)\n");
	}
	if (e_abs < TOL_TABLA) {
		printf("  Interpretacion          : |e| < 1e-6 (precision de la tabla): error despreciable.\n");
	} else if (e_signado > 0) {
		printf("  Interpretacion          : e > 0 -> SUBESTIMA la integral.\n");
	} else {
		printf("  Interpretacion          : e < 0 -> SOBREESTIMA la integral.\n");
	}
#else
	printf("Error exacto: no disponible (USAR_I_EXACTA = 0, no se conoce la integral exacta).\n");
	(void)I_exacta; (void)e_signado; (void)e_abs; (void)e_porc;
#endif
	
	/* ---------------- Error teorico ---------------- */
#if USAR_FDER
	K = coef_error(n);
	potencia = pow(b - a, 2 * n + 1);
	fd_ok = 1;
	fdmin = fdmax = 0.0;
	for (i = 0; i <= N_MUESTRAS; i++) {
		xs = a + (b - a) * i / N_MUESTRAS;
		v = fder(xs);
		if (!es_finito(v)) { fd_ok = 0; break; }
		if (i == 0) { fdmin = fdmax = v; }
		if (v < fdmin) fdmin = v;
		if (v > fdmax) fdmax = v;
	}
	
	printf("\nError teorico (no esta en el apunte): e = Kn * (b-a)^(2n+1) * f^(2n)(xi)\n");
	printf("  Kn = (n!)^4 / ((2n+1) * ((2n)!)^3) = %.4e   (n = %d)\n", K, n);
	if (!fd_ok) {
		printf("  [WARNING] f^(%d) no es finita en alguna parte de [a, b]: no se puede acotar el error.\n", 2 * n);
		(void)fdabs; (void)cota; (void)e_teorico;
	} else {
		fdabs = (fabs(fdmin) > fabs(fdmax)) ? fabs(fdmin) : fabs(fdmax);
		printf("  f^(%d) en [a, b]         : min = %.6f, max = %.6f   (muestreo de %d puntos)\n",
			   2 * n, lim6(fdmin), lim6(fdmax), N_MUESTRAS + 1);
		if (fdabs < TOL_CERO) {
			printf("  f^(%d) = 0 en [a, b]     -> Gauss de %d puntos es EXACTO (grado <= %d).\n", 2 * n, n, 2 * n - 1);
		} else if (fdmax - fdmin < TOL_CERO) {
			e_teorico = K * potencia * fdmax;
			printf("  f^(%d) constante         : se usa su valor exacto\n", 2 * n);
			printf("  Error teorico           : e = Kn*(b-a)^%d*f^(%d) = %+.6e\n", 2 * n + 1, 2 * n, e_teorico);
		} else {
			cota = K * potencia * fdabs;
			printf("  f^(%d) no es constante   : se usa la COTA del intervalo (max|f^(%d)|)\n", 2 * n, 2 * n);
			printf("  Cota de |e|             : Kn*(b-a)^%d*max|f^(%d)| = %.6e\n", 2 * n + 1, 2 * n, cota);
		}
		if (fdabs >= TOL_CERO) {
			if (fdmin >= -TOL_CERO)
				printf("  Interpretacion          : f^(%d) >= 0 en todo [a, b] -> e > 0 -> SUBESTIMA.\n", 2 * n);
			else if (fdmax <= TOL_CERO)
				printf("  Interpretacion          : f^(%d) <= 0 en todo [a, b] -> e < 0 -> SOBREESTIMA.\n", 2 * n);
			else
				printf("  Interpretacion          : f^(%d) cambia de signo en [a, b] -> no se puede decidir.\n", 2 * n);
		}
	}
#else
#if VER_DETALLE
	printf("\nError teorico: no disponible (USAR_FDER = 0, no se definio f^(%d)).\n", 2 * n);
#endif
	(void)fdmin; (void)fdmax; (void)fdabs; (void)xs; (void)v; (void)K; (void)potencia;
	(void)cota; (void)e_teorico; (void)fd_ok;
#endif
	
	return 0;
}
