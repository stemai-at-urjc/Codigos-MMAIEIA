function [xh,uh,A,rhs] = bvp(a,b,N,mu,eta,sigma,bvpfun,ua,ub)
%BVP  Resolución de un problema de contorno 1D mediante
%     diferencias finitas centradas.
%
% Resuelve
%
%   -mu*u''(x) + eta*u'(x) + sigma*u(x) = f(x)
%
% en (a,b), con condiciones de contorno
%
%   u(a) = ua
%   u(b) = ub
%
% usando N nodos interiores uniformemente espaciados.
%
% Entradas:
%   a,b      extremos del intervalo
%   N        numero de nodos interiores
%   mu       coeficiente difusivo
%   eta      coeficiente convectivo
%   sigma    coeficiente reactivo
%   bvpfun   funcion fuente f(x)
%   ua,ub    valores de contorno
%
% Salidas:
%   xh       nodos de la discretizacion
%   uh       solucion numerica

arguments
    a (1,1) double
    b (1,1) double {mustBeGreaterThan(b,a)}
    N (1,1) double {mustBeInteger,mustBePositive}
    mu (1,1) double
    eta (1,1) double
    sigma (1,1) double
    bvpfun (1,1) function_handle
    ua (1,1) double
    ub (1,1) double
end

% Paso de malla
h = (b-a)/(N+1);

% Nodos (incluyendo frontera)
xh = linspace(a,b,N+2).';

% Coeficientes de diferencias finitas
alpha = -mu/h^2 - eta/(2*h);
beta  =  2*mu/h^2 + sigma;
gamma = -mu/h^2 + eta/(2*h);

% Matriz tridiagonal
A = spdiags( ...
    [alpha*ones(N,1), ...
    beta *ones(N,1), ...
    gamma*ones(N,1)], ...
    -1:1,N,N);

% Nodos interiores
xi = xh(2:end-1);

% Término independiente
rhs = bvpfun(xi);
rhs = rhs(:);

if length(rhs) ~= N
    error('La función bvpfun debe devolver un vector de longitud N.');
end

% Incorporación de las condiciones de contorno
rhs(1)   = rhs(1)   - alpha*ua;
rhs(end) = rhs(end) - gamma*ub;

% Resolución del sistema lineal
ui = A\rhs;

% Añadir los valores de contorno
uh = [ua; ui; ub];

end