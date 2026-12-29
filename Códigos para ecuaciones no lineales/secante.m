function [zero,res,niter] = secante(fun,x0,x1,tol,nmax)
%SECANTE Aproxima una raiz mediante el metodo de la secante.
%
%   [ZERO,RES,NITER] = SECANTE(FUN,X0,X1,TOL,NMAX)
%
%   FUN   : funcion cuya raiz se desea calcular.
%   X0,X1 : semillas iniciales.
%   TOL   : tolerancia para el incremento.
%   NMAX  : numero maximo de iteraciones.
%
%   ZERO  : aproximacion de la raiz.
%   RES   : residuo f(ZERO).
%   NITER : numero de iteraciones realizadas.

f0 = fun(x0);
f1 = fun(x1);

for niter = 1:nmax

    % Evitar division por cero
    if abs(f1 - f0) < eps
        error('Denominador nulo en el metodo de la secante.');
    end

    % Paso de secante
    x2 = x1 - f1*(x1 - x0)/(f1 - f0);

    % Criterio de parada
    if abs(x2 - x1) < tol
        zero = x2;
        res  = fun(zero);
        return
    end

    % Actualizar variables
    x0 = x1;
    f0 = f1;

    x1 = x2;
    f1 = fun(x1);

end

warning('No converge en el numero maximo de iteraciones.');

zero = x2;
res  = fun(zero);
