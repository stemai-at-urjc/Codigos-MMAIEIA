function [xh,uh,A,rhs] = bvp_up(a,b,N,mu,eta,sigma,...
    bvpfun,ua,ub,rho)
%BVP_UP Solución de un problema de contorno 1D mediante
%       diferencias finitas con discretización upwind.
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
% El parámetro rho controla la discretización de la
% derivada convectiva:
%
%   rho = 1   -> upwind hacia atrás
%   rho = 0   -> upwind hacia delante
%   rho = 1/2 -> diferencias centradas
%
% Entradas:
%   a,b      extremos del intervalo
%   N        número de nodos interiores
%   mu       coeficiente difusivo
%   eta      coeficiente convectivo
%   sigma    coeficiente reactivo
%   bvpfun   término fuente f(x)
%   ua,ub    condiciones de contorno
%   rho      parámetro del esquema convectivo
%
% Salidas:
%   xh       nodos de la discretización
%   uh       solución numérica
%   A        matriz del sistema lineal

% Paso de malla
h = (b-a)/(N+1);

% Nodos de discretización
xh = linspace(a,b,N+2).';

% Coeficientes básicos
diff = mu/h^2;
conv = eta/(2*h);

% Coeficientes de la matriz tridiagonal
alpha = -diff - 2*rho*conv;
beta  =  2*diff + sigma + 2*(2*rho-1)*conv;
gamma = -diff + 2*(1-rho)*conv;

% Matriz del sistema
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

% Solución completa
uh = [ua; ui; ub];

end