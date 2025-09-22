/*
 * Click nbfs://nbhost/SystemFileSystem/Templates/Licenses/license-default.txt to change this license
 * Click nbfs://nbhost/SystemFileSystem/Templates/Classes/Class.java to edit this template
 */
package Implementaciones;

import java.util.ArrayList;
import java.util.List;
import java.util.function.DoubleUnaryOperator;

/**
 *
 * @author jpdl2
 */
public class RaicesFunciones {
    private int iteraciones;
    private final List<Iteracion> pasos;

    public RaicesFunciones() {
        this.iteraciones = 0;
        this.pasos = new ArrayList<>();
    }

    public int getIteraciones() {
        return iteraciones;
    }

    public List<Iteracion> getPasos() {
        return pasos;
    }

    public double biseccion(DoubleUnaryOperator f, double xi, double xf, double eamax) {
        pasos.clear();
        double xr = 0, xrAnterior = 0, ea = 100;
        iteraciones = 0;

        if (f.applyAsDouble(xi) * f.applyAsDouble(xf) > 0) {
            throw new IllegalArgumentException("El intervalo no es valido");
        }

        do {
            xrAnterior = xr;
            xr = (xi + xf) / 2.0;
            iteraciones++;

            if (iteraciones > 1) {
                ea = Math.abs((xr - xrAnterior) / xr) * 100;
            }

            double fxi = f.applyAsDouble(xi);
            double fxf = f.applyAsDouble(xf);
            double fxr = f.applyAsDouble(xr);

            pasos.add(new Iteracion(iteraciones, xi, xf, xr, fxi, fxf, fxr, ea));

            if (fxi * fxr < 0) {
                xf = xr;
            } else {
                xi = xr;
            }

        } while (ea > eamax && iteraciones < 1000);

        return xr;
    }

    public double reglaFalsa(DoubleUnaryOperator f, double xi, double xf, double eamax) {
        pasos.clear();
        double xr = 0, xrAnterior = 0, ea = 100;
        iteraciones = 0;

        if (f.applyAsDouble(xi) * f.applyAsDouble(xf) > 0) {
            throw new IllegalArgumentException("El intervalo no es valido");
        }

        do {
            xrAnterior = xr;
            double fxi = f.applyAsDouble(xi);
            double fxf = f.applyAsDouble(xf);
            xr = xf - (fxf * (xi - xf)) / (fxi - fxf);
            iteraciones++;

            if (iteraciones > 1) {
                ea = Math.abs((xr - xrAnterior) / xr) * 100;
            }

            double fxr = f.applyAsDouble(xr);

            pasos.add(new Iteracion(iteraciones, xi, xf, xr, fxi, fxf, fxr, ea));

            if (fxi * fxr < 0) {
                xf = xr;
            } else {
                xi = xr;
            }

        } while (ea > eamax && iteraciones < 1000);

        return xr;
    }
    
    public double newtonRaphson(DoubleUnaryOperator f, DoubleUnaryOperator df, double xi, double eamax) {
        pasos.clear();
        double xr = xi, xrAnterior, ea = 100;
        iteraciones = 0;

        do {
            xrAnterior = xr;
            double fxi = f.applyAsDouble(xr);
            double dfxi = df.applyAsDouble(xr);

            if (dfxi == 0) {
                throw new ArithmeticException("Error derivada igual a 0");
            }

            xr = xr - (fxi / dfxi);
            iteraciones++;

            if (iteraciones > 1) {
                ea = Math.abs((xr - xrAnterior) / xr) * 100;
            }

            pasos.add(new Iteracion(
                iteraciones,
                xrAnterior,         
                0,              
                xr,              
                fxi,          
                0,              
                f.applyAsDouble(xr),
                ea
            ));

        } while (ea > eamax && iteraciones < 1000);

        return xr;
    }

    public double secante(DoubleUnaryOperator f, double x0, double x1, double eamax) {
        pasos.clear();
        double xr = 0, ea = 100;
        iteraciones = 0;

        do {
            double fx0 = f.applyAsDouble(x0);
            double fx1 = f.applyAsDouble(x1);

            if (fx1 - fx0 == 0) {
                throw new ArithmeticException("Division entre 0 en metodo de la secante");
            }

            xr = x1 - fx1 * (x0 - x1) / (fx0 - fx1);
            iteraciones++;

            if (iteraciones > 1) {
                ea = Math.abs((xr - x1) / xr) * 100;
            }

            pasos.add(new Iteracion(iteraciones, x0, x1, xr, fx0, fx1, f.applyAsDouble(xr), ea));

            x0 = x1;
            x1 = xr;

        } while (ea > eamax && iteraciones < 1000);

        return xr;
    }
}