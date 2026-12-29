function [zero,res,niter] = puntofijo(phi,x0,tol,nmax)
%PUNTOFIJO Método de iteración de punto fijo.
%
%   [ZERO,RES,NITER] = PUNTOFIJO(PHI,X0,TOL,NMAX)
%   aproxima un punto fijo de la función PHI partiendo
%   de la estimación inicial X0.
%
%   El método se detiene cuando:
%       |x_{k+1} - x_k| < TOL
%   o cuando se alcanza NMAX iteraciones.
%   en punto fijo el residual coincide exactamente con la diferencia 
%   entre dos iteraciones consecutivas.
%   Entradas:
%       PHI  - función de iteración
%       X0   - aproximación inicial
%       TOL  - tolerancia
%       NMAX - máximo número de iteraciones
%
%   Salidas:
%       ZERO  - aproximación del punto fijo
%       RES   - residual |phi(ZERO)-ZERO|
%       NITER - número de iteraciones realizadas

x = x0;

for niter = 1:nmax

    xnew = phi(x);

    if abs(xnew - x) < tol
        zero = xnew;
        res  = abs(phi(zero) - zero);
        return
    end

    x = xnew;

end

warning('Se alcanzó el número máximo de iteraciones.');

zero = x;
res = abs(phi(zero) - zero);

end