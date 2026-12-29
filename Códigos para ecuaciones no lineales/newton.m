function [zero,res,niter] = newton(fun,dfun,x0,tol,nmax)
%NEWTON Método de Newton-Raphson.
%
%   [ZERO,RES,NITER] = NEWTON(FUN,DFUN,X0,TOL,NMAX)
%   aproxima una raíz de la función FUN utilizando el
%   método de Newton-Raphson a partir de la semilla X0.
%
%   Entradas:
%       FUN   - función cuyo cero se desea calcular
%       DFUN  - derivada de FUN
%       X0    - aproximación inicial
%       TOL   - tolerancia
%       NMAX  - número máximo de iteraciones
%
%   Salidas:
%       ZERO  - aproximación de la raíz
%       RES   - residual f(ZERO)
%       NITER - número de iteraciones realizadas

x = x0;

for niter = 1:nmax

    fx  = fun(x);
    dfx = dfun(x);

    if abs(dfx) < eps
        error('La derivada es demasiado pequeña.');
    end

    delta = -fx/dfx;
    xnew = x + delta;

    if abs(delta) < tol
        zero = xnew;
        res = fun(zero);
        return
    end

    x = xnew;

end

warning('Se alcanzó el número máximo de iteraciones.');

zero = x;
res = fun(zero);

end