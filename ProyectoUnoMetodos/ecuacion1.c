// 5_ecuacion1.c
// Solución de EDO y' = x - y con Runge-Kutta 4

#include <stdio.h>
#include <math.h>
#include <stdlib.h>

// ============================================================================
// PARÁMETROS CONFIGURABLES
// ============================================================================
#define EDO_FUNCION(x,y)    ((x) - (y))                  // y' = x - y
#define SOLUCION_EXACTA(x)  ((x) - 1 + 2*exp(-(x)))      // Solución analítica
#define X_INICIAL           0.0                          // x inicial
#define X_FINAL             5.0                          // x final
#define Y_INICIAL           1.0                          // y(x₀)
#define PASO_H              0.1                          // Paso de integración
#define NOMBRE_GRAFICO      "rk4_grafico.png"            // Nombre archivo PNG
#define ANCHO_GRAFICO       800                          // Ancho en píxeles
#define ALTO_GRAFICO        600                          // Alto en píxeles
// ============================================================================

// ============================================================================
// FUNCIÓN RUNGE-KUTTA 4
// ============================================================================
double rk4(double x, double y, double h) {
    double k1 = EDO_FUNCION(x, y);
    double k2 = EDO_FUNCION(x + h/2, y + h*k1/2);
    double k3 = EDO_FUNCION(x + h/2, y + h*k2/2);
    double k4 = EDO_FUNCION(x + h, y + h*k3);
    return y + h*(k1 + 2*k2 + 2*k3 + k4)/6;
}

int main() {
    double x = X_INICIAL, y = Y_INICIAL;
    int paso = 0;
    
    // ============================================================================
    // CONFIGURACIÓN DE ARCHIVOS
    // ============================================================================
    FILE *datos_sol = fopen("rk4_solucion.dat", "w");
    FILE *datos_err = fopen("rk4_error.dat", "w");
    FILE *script_gp = fopen("rk4_plot.gp", "w");
    
    // ============================================================================
    // INFORMACIÓN EN CONSOLA
    // ============================================================================
    printf("╔═══════════════════════════════════════════════════════════════╗\n");
    printf("║           ECUACIÓN DIFERENCIAL: y' = x - y                   ║\n");
    printf("╚═══════════════════════════════════════════════════════════════╝\n\n");
    
    printf("CONFIGURACIÓN:\n");
    printf("  Ecuación:         y' = x - y\n");
    printf("  Solución exacta:  y(x) = x - 1 + 2e⁻ˣ\n");
    printf("  Condición inicial: y(%.1f) = %.1f\n", X_INICIAL, Y_INICIAL);
    printf("  Intervalo:        [%.1f, %.1f]\n", X_INICIAL, X_FINAL);
    printf("  Paso h:           %.3f\n\n", PASO_H);
    
    printf("PROCESO DE CÁLCULO (Runge-Kutta 4):\n");
    printf("┌──────┬────────┬───────────┬───────────┬───────────┐\n");
    printf("│ Paso │   x    │   y_RK4   │ y_Exacta  │  Error    │\n");
    printf("├──────┼────────┼───────────┼───────────┼───────────┤\n");
    
    // ============================================================================
    // MÉTODO RUNGE-KUTTA 4
    // ============================================================================
    while (x <= X_FINAL + PASO_H/2) {
        double exacta = SOLUCION_EXACTA(x);
        double error = fabs(y - exacta);
        
        // Mostrar cada 5 pasos para no saturar consola
        if (paso % 5 == 0) {
            printf("│ %4d │ %6.2f │ %9.5f │ %9.5f │ %9.5f │\n", 
                   paso, x, y, exacta, error);
        }
        
        // Guardar en archivos
        fprintf(datos_sol, "%.6f %.6f\n", x, y);
        fprintf(datos_err, "%.6f %.6f\n", x, error);
        
        // Último punto
        if (x >= X_FINAL) break;
        
        // Calcular siguiente punto con RK4
        y = rk4(x, y, PASO_H);
        x += PASO_H;
        paso++;
    }
    
    printf("├──────┴────────┴───────────┴───────────┴───────────┤\n");
    printf("│ ✓ CÁLCULO COMPLETADO (%d pasos)                    │\n", paso);
    printf("└───────────────────────────────────────────────────┘\n\n");
    
    fclose(datos_sol);
    fclose(datos_err);
    
    // ============================================================================
    // CREAR SCRIPT GNUPLOT
    // ============================================================================
    fprintf(script_gp, "# Script para Runge-Kutta 4\n");
    fprintf(script_gp, "set terminal pngcairo size %d,%d enhanced font 'Arial,10'\n", 
            ANCHO_GRAFICO, ALTO_GRAFICO);
    fprintf(script_gp, "set output '%s'\n", NOMBRE_GRAFICO);
    fprintf(script_gp, "set title 'Método de Runge-Kutta 4: y' = x - y'\n");
    fprintf(script_gp, "set xlabel 'x'\n");
    fprintf(script_gp, "set ylabel 'y(x)'\n");
    fprintf(script_gp, "set grid\n");
    fprintf(script_gp, "set key top left box\n");
    fprintf(script_gp, "set xrange [%f:%f]\n", X_INICIAL, X_FINAL);
    
    fprintf(script_gp, "plot 'rk4_solucion.dat' w lp pt 7 ps 0.5 lc rgb '#0066CC' title 'Solución RK4', \\\n");
    fprintf(script_gp, "     x - 1 + 2*exp(-x) w l lw 2 lc rgb '#FF3333' title 'Solución exacta', \\\n");
    fprintf(script_gp, "     'rk4_error.dat' u 1:2 w l lw 1 lc rgb '#00AA00' axes x1y2 title 'Error'\n");
    
    fprintf(script_gp, "\n# Configurar segundo eje Y para error\n");
    fprintf(script_gp, "set y2tics\n");
    fprintf(script_gp, "set y2label 'Error absoluto'\n");
    
    fclose(script_gp);
    
    // ============================================================================
    // EJECUTAR GNUPLOT AUTOMÁTICAMENTE
    // ============================================================================
    printf("GENERANDO GRÁFICO...\n");
    printf("─────────────────────────────────────────────────────────────\n");
    
    int resultado = system("gnuplot rk4_plot.gp");
    
    if (resultado == 0) {
        printf("✓ Gráfico generado exitosamente: %s\n", NOMBRE_GRAFICO);
    } else {
        printf("⚠ No se pudo generar el gráfico automáticamente\n");
        printf("  Para generarlo manualmente ejecute: gnuplot rk4_plot.gp\n");
    }
    
    // ============================================================================
    // CÁLCULO DE ERRORES GLOBALES
    // ============================================================================
    printf("\nANÁLISIS DE ERRORES:\n");
    printf("─────────────────────────────────────────────────────────────\n");
    
    // Releer archivo de error para análisis
    FILE *err_file = fopen("rk4_error.dat", "r");
    double error_max = 0.0, error_promedio = 0.0;
    int puntos_err = 0;
    double x_err, err_val;
    
    while (fscanf(err_file, "%lf %lf", &x_err, &err_val) == 2) {
        if (err_val > error_max) error_max = err_val;
        error_promedio += err_val;
        puntos_err++;
    }
    fclose(err_file);
    
    if (puntos_err > 0) {
        error_promedio /= puntos_err;
    }
    
    printf("  Error máximo:      %.6f\n", error_max);
    printf("  Error promedio:    %.6f\n", error_promedio);
    printf("  Puntos calculados: %d\n", puntos_err);
    printf("  Valor final:       y(%.2f) = %.6f\n", X_FINAL, y);
    printf("  Valor exacto:      y(%.2f) = %.6f\n", X_FINAL, SOLUCION_EXACTA(X_FINAL));
    
    // ============================================================================
    // INFORMACIÓN DE ARCHIVOS GENERADOS
    // ============================================================================
    printf("\nARCHIVOS GENERADOS:\n");
    printf("─────────────────────────────────────────────────────────────\n");
    printf("  rk4_solucion.dat    → Solución numérica\n");
    printf("  rk4_error.dat       → Error en cada punto\n");
    printf("  rk4_plot.gp         → Script de Gnuplot\n");
    printf("  %s     → Imagen del gráfico\n", NOMBRE_GRAFICO);
    
    printf("\n╔═══════════════════════════════════════════════════════════════╗\n");
    printf("║                       PROCESO COMPLETADO                      ║\n");
    printf("╚═══════════════════════════════════════════════════════════════╝\n");
    
    return 0;
}