%% Método de Newton para sistemas no lineales

clear;
close all;
clc;

%% Definición del sistema

syms x y

f = % Rellenar
g = % Rellenar

F = [f; g];

J = jacobian(F,[x,y]);


%% Funciones numéricas

FN = matlabFunction(F,'Vars',[x y]);
JN = matlabFunction(J,'Vars',[x y]);



%% Parámetros

tol  = 1e-8;
nmax = 100;

%% Inicialización

p =  % Semilla inicial. Rellenar

err = inf;
res = inf;

niter = 0;

hist = zeros(2,nmax);

%% Método de Newton

tic

while err > tol && niter < nmax

    Fk = FN(p(1),p(2));
    Jk = JN(p(1),p(2));

    d = -Jk\Fk;

    p = p + d;

    err = norm(d);
    res = norm(FN(p(1),p(2)));

    niter = niter + 1;

    hist(:,niter) = p;

end

tiempo = toc;

%% Resultados

fprintf('\nRESULTADOS\n');
fprintf('---------------------------\n');
fprintf('Iteraciones : %d\n',niter);
fprintf('Tiempo      : %.6e s\n',tiempo);
fprintf('Error final : %.3e\n',err);
fprintf('Residuo     : %.3e\n',res);

sol_newton = p

