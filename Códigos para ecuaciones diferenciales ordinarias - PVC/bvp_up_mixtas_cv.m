function [xh,uh,A,rhs] = bvp_up_mixtas( ...
       a,b,N,D,V,q,bvpfun,...
       c11,c12,c21,c22,...
       ua,ub,esquema)
%BVP_UP_MIXTAS
%
% Resuelve el problema
%
%   -D(x)u'' + V(x)u' + q(x)u = f(x)
%
% en (a,b), con condiciones mixtas
%
%   c11*u'(a) + c12*u(a) = ua
%   c21*u'(b) + c22*u(b) = ub
%
% usando diferencias finitas.
%
% esquema = 'C'  -> diferencias centradas
% esquema = 'U'  -> upwind
%
% Salidas:
%   xh   nodos de la malla
%   uh   solución numérica
%   A    matriz del sistema
%   rhs  segundo miembro

%--------------------------------------------------
% Validación de datos
%--------------------------------------------------

if c11==0 && c12==0
    error('Condición izquierda incorrecta.');
end

if c21==0 && c22==0
    error('Condición derecha incorrecta.');
end

if ~(esquema=='C' || esquema=='U')
    error('El esquema debe ser ''C'' o ''U''.');
end

%--------------------------------------------------
% Malla
%--------------------------------------------------

h  = (b-a)/(N+1);

xh = linspace(a,b,N+2).';

xi = xh(2:end-1);

%--------------------------------------------------
% Coeficientes interiores
%--------------------------------------------------

Di = D(xi);
Vi = V(xi);
Qi = q(xi);

switch esquema

    case 'C'

        west   = -Di/h^2 - Vi/(2*h);
        center =  2*Di/h^2 + Qi;
        east   = -Di/h^2 + Vi/(2*h);

    case 'U'

        rho = 0.5*ones(size(Vi));

        idx = (Vi~=0);

        rho(idx) = 0.5 + abs(Vi(idx))./(2*Vi(idx));

        west   = -Di/h^2 - Vi.*rho/h;

        center = 2*Di/h^2 ...
               + Vi.*(2*rho-1)/h ...
               + Qi;

        east   = -Di/h^2 + Vi.*(1-rho)/h;

end

%--------------------------------------------------
% Término fuente
%--------------------------------------------------

fi = bvpfun(xi);
fi = fi(:);

%--------------------------------------------------
% Tipo de contornos
%--------------------------------------------------

robinIzq  = (c11~=0);
robinDcha = (c21~=0);

%--------------------------------------------------
% Sistema global
%--------------------------------------------------

M   = N+2;
A   = zeros(M,M);
rhs = zeros(M,1);

%--------------------------------------------------
% Condición izquierda
%--------------------------------------------------

if robinIzq

    % c11*u'(a) + c12*u(a) = ua
    % u'(a) ≈ (u2-u1)/h

    A(1,1) = c12 - c11/h;
    A(1,2) = c11/h;

    rhs(1) = ua;

else

    % Dirichlet

    A(1,1) = c12;

    rhs(1) = ua;

end

%--------------------------------------------------
% Ecuaciones interiores
%--------------------------------------------------

for k = 1:N

    fila = k+1;

    A(fila,fila-1) = west(k);
    A(fila,fila  ) = center(k);
    A(fila,fila+1) = east(k);

    rhs(fila) = fi(k);

end

%--------------------------------------------------
% Condición derecha
%--------------------------------------------------

if robinDcha

    % c21*u'(b) + c22*u(b) = ub
    % u'(b) ≈ (uM-u(M-1))/h

    A(M,M-1) = -c21/h;
    A(M,M  ) =  c22 + c21/h;

    rhs(M) = ub;

else

    % Dirichlet

    A(M,M) = c22;

    rhs(M) = ub;

end

%--------------------------------------------------
% Resolución
%--------------------------------------------------

uh = A\rhs;

end