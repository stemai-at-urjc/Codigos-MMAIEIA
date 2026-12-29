function [zero,res,niter] = aitken(phi,x0,tol,nmax)
%AITKEN Aceleración Δ² de Aitken para iteraciones de punto fijo.
%
%   [ZERO,RES,NITER] = AITKEN(PHI,X0,TOL,NMAX)
%   aproxima un punto fijo de PHI a partir de X0 mediante
%   la aceleración Δ² de Aitken.
%
%   El método se detiene cuando:
%       |x_{k+1} - x_k| < TOL
%   o cuando se alcanza NMAX iteraciones.
%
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

    gx  = phi(x);
    ggx = phi(gx);

    denom = ggx - 2*gx + x;

    % Comprobación de estabilidad numérica
    if abs(denom) < eps
        warning('Denominador cercano a cero en la fórmula de Aitken.');
        break
    end

    xnew = x - (gx - x)^2/denom;

    if abs(xnew - x) < tol
        zero = xnew;
        res  = abs(phi(zero) - zero);
        return
    end

    x = xnew;

end

warning('Se alcanzó el número máximo de iteraciones.');

zero = x;
res  = abs(phi(zero) - zero);

end
