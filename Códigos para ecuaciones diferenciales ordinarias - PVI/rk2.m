function [t,u] = rk2(odefun,tspan,y0,Nh,varargin)
%RK2 Metodo de Heun (Runge-Kutta de orden 2)
%
%   y' = f(t,y)
%   y(t0) = y0
%
%   [T,U] = RK2(ODEFUN,TSPAN,Y0,NH)
%
%   utiliza el esquema
%
%      k1 = f(t_n,y_n)
%      k2 = f(t_n+h,y_n+h*k1)
%
%      y_{n+1} = y_n + h/2*(k1+k2)

t0 = tspan(1);
tf = tspan(2);

h = (tf-t0)/Nh;
t = linspace(t0,tf,Nh+1).';

y0 = y0(:);
m  = numel(y0);

u = zeros(Nh+1,m);
u(1,:) = y0.';

for n = 1:Nh

    yn = u(n,:).';

    k1 = odefun(t(n),yn,varargin{:});

    k2 = odefun( ...
        t(n)+h, ...
        yn+h*k1, ...
        varargin{:});

    u(n+1,:) = (yn + 0.5*h*(k1+k2)).';

end

end