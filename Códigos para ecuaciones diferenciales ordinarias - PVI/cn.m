function [t,u] = cn(odefun,tspan,y0,Nh,varargin)
%CN Metodo de Crank-Nicolson para PVI
%
%   y' = f(t,y)
%   y(t0) = y0
%
%   [T,U] = CN(ODEFUN,TSPAN,Y0,NH)
%
%   utiliza el esquema
%
%   y_{n+1} = y_n + h/2 [f(t_n,y_n)+f(t_{n+1},y_{n+1})]

t0 = tspan(1);
tf = tspan(2);

h = (tf-t0)/Nh;
t = linspace(t0,tf,Nh+1).';

y0 = y0(:);
m = numel(y0);

u = zeros(Nh+1,m);
u(1,:) = y0.';

if ~exist('OCTAVE_VERSION','builtin')
    options = optimoptions('fsolve',...
        'Display','off',...
        'FunctionTolerance',1e-8);
else
    options = optimset('Display','off');
end

for n = 1:Nh

    yn = u(n,:).';
    tn = t(n);
    tnp = t(n+1);

    fn = odefun(tn,yn,varargin{:});

    % Predictor de Euler explicito
    w0 = yn + h*fn;

    % Ecuacion de Crank-Nicolson
    G = @(w) w - yn ...
        - 0.5*h*( fn + odefun(tnp,w,varargin{:}) );

    w = fsolve(G,w0,options);

    u(n+1,:) = w.';
end

end