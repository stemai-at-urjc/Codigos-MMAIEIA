function [zero,res,niter] = bisection(fun,a,b,tol,nmax)
%BISECTION Método de la bisección.
%
%   [ZERO,RES,NITER] = BISECTION(FUN,A,B,TOL,NMAX)
%   aproxima una raíz de FUN en el intervalo [A,B].
%
%   Entradas:
%       FUN  - función anónima o manejador de función
%       A,B  - extremos del intervalo inicial
%       TOL  - tolerancia
%       NMAX - máximo número de iteraciones
%
%   Salidas:
%       ZERO  - aproximación de la raíz
%       RES   - residual f(ZERO)
%       NITER - iteraciones realizadas

fa = fun(a);
fb = fun(b);

% Comprobación inicial
if fa*fb > 0
    error('La función debe cambiar de signo en [A,B].');
end

% Comprobar si los extremos son raíces
if fa == 0
    zero = a;
    res = 0;
    niter = 0;
    return
end

if fb == 0
    zero = b;
    res = 0;
    niter = 0;
    return
end

for niter = 1:nmax

    zero = (a+b)/2;
    fzero = fun(zero);

    % ¿Hemos encontrado la raíz?
    if fzero == 0
        res = 0;
        return
    end

    % Criterio de parada basado en el intervalo
    if (b-a)/2 < tol
        res = fzero;
        return
    end

    % Selección del nuevo intervalo
    if fa*fzero < 0
        b = zero;
        fb = fzero;
    else
        a = zero;
        fa = fzero;
    end

end

warning('Se alcanzó el número máximo de iteraciones.');

res = fzero;

end