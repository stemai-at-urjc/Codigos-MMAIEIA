function [t,u] = beuler(odefun,tspan,y0,Nh,varargin)
%BEULER Metodo de Euler implicito (Euler hacia atras).
%
%   [T,U] = BEULER(ODEFUN,TSPAN,Y0,NH)
%
%   resuelve
%
%       y' = f(t,y),
%       y(t0) = y0
%
%   mediante Euler implicito usando NH pasos.

t0 = tspan(1);
tf = tspan(2);

h = (tf-t0)/Nh;
t = linspace(t0,tf,Nh+1).';

y0 = y0(:);
m  = numel(y0);

u = zeros(Nh+1,m);
u(1,:) = y0.';

if ~exist('OCTAVE_VERSION','builtin')
    options = optimoptions('fsolve', ...
        'Display','off', ...
        'FunctionTolerance',1e-8);
else
    options = optimset('Display','off');
end

for n = 1:Nh

    yn  = u(n,:).';
    tnp = t(n+1);

    % Prediccion de Euler explicito
    w0 = yn + h*odefun(t(n),yn,varargin{:});

    % Ecuacion no lineal de Euler implicito
    G = @(w) w - yn - ...
        h*odefun(tnp,w,varargin{:});

    if ~exist('OCTAVE_VERSION','builtin')
        w = fsolve(G,w0,options);
    else
        w = fsolve(G,w0,options);
    end

    u(n+1,:) = w.';
end

end