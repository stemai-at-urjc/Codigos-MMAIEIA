function [zero,res,niter] = regulafalsi(fun,a,b,tol,nmax)
%REGULAFALSI Método de la Regla Falsa (Regula Falsi).
%
%   [ZERO,RES,NITER] = REGULAFALSI(FUN,A,B,TOL,NMAX)
%   aproxima una raíz de FUN en el intervalo [A,B].
%
%   Entradas:
%       FUN   - función anónima o manejador de función
%       A,B   - extremos del intervalo inicial
%       TOL   - tolerancia para el residual
%       NMAX  - número máximo de iteraciones
%
%   Salidas:
%       ZERO  - aproximación de la raíz
%       RES   - residual f(ZERO)
%       NITER - número de iteraciones realizadas

fa = fun(a);
fb = fun(b);

% Comprobar cambio de signo
if fa*fb > 0
    error('FUN debe cambiar de signo en [A,B].');
end

for niter = 1:nmax

    % Fórmula de la Regula Falsi
    zero = (a*fb - b*fa)/(fb - fa);

    fzero = fun(zero);

    % Criterio de parada
    % parar con el error entre iteraciones:
    % if abs(zero - zero_old) < tol
    % usar ambos
    % if abs(fzero) < tol || abs(zero-zero_old) < tol
    if abs(fzero) < tol
        res = fzero;
        return
    end

    % Actualización del intervalo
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













