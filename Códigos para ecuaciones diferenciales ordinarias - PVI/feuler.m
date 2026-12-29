function [t,u] = feuler(odefun,tspan,y0,Nh,varargin)

h = (tspan(2)-tspan(1))/Nh;
t = linspace(tspan(1),tspan(2),Nh+1).';

y0 = y0(:);
m  = numel(y0);

u = zeros(Nh+1,m);
u(1,:) = y0.';

for n = 1:Nh
    u(n+1,:) = u(n,:) + ...
        h*odefun(t(n),u(n,:).',varargin{:}).';
end

end