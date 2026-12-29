%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Descenso por gradiente para mínimos cuadrados no lineales
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear;
close all;
clc;

%% Definición del problema

syms x y real

f =  % rellenar
g =  % rellenar

F = [f; g];

J = jacobian(F,[x,y]);

%% Funciones numéricas

Ffun = matlabFunction(F,'Vars',{x,y});
Jfun = matlabFunction(J,'Vars',{x,y});



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parámetros numéricos
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tol = 1e-6;
nmax = 10000;

alpha =  % tasa de aprendizaje. Rellenar

p =  % semilla. Rellenar

err   = inf;
niter = 0;

historial = zeros(2,nmax);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Descenso por gradiente
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic

while err > tol && niter < nmax

    Fk = Ffun(p(1),p(2));
    Jk = Jfun(p(1),p(2));

    % gradiente de Phi = 1/2 ||F||²
    grad = Jk'*Fk;

    % paso de descenso
    d = -alpha*grad;

    % actualización
    p = p + d;

    niter = niter + 1;

    historial(:,niter) = p;

    err = norm(d);
    res = norm(Fk);

end

tiempo = toc;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Resultados
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

solucion = p;

fprintf('\nRESULTADOS\n');
fprintf('-------------------------\n');
fprintf('Iteraciones : %d\n',niter);
fprintf('Error final : %.3e\n',err);
fprintf('Residuo     : %.3e\n',res);
fprintf('x           : %.10f\n',solucion(1));
fprintf('y           : %.10f\n',solucion(2));
fprintf('Tiempo      : %.6f s\n',tiempo);

