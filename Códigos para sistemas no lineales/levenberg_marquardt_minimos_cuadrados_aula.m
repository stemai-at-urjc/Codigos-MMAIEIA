%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Método de Levenberg-Marquardt (lambda fijo)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear;
close all;
clc;

%% Definición del problema
syms x y real

f = % Rellenar
g = % Rellenar


F = [f; g];
J = jacobian(F,[x,y]);

%% Funciones numéricas
Ffun = matlabFunction(F,'Vars',{x,y});
Jfun = matlabFunction(J,'Vars',{x,y});



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parámetros numéricos
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tol    = 1e-6;
nmax   = 100;

lambda =      % parámetro LM fijo. Rellenar

p = % Semilla inicial. Rellenar

err   = inf;
niter = 0;

historial = zeros(2,nmax);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Levenberg-Marquardt
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic

while err > tol && niter < nmax

    Fk = Ffun(p(1),p(2));
    Jk = Jfun(p(1),p(2));

    A = Jk'*Jk;
    g = Jk'*Fk;

    % Paso LM
    d = -(A + lambda*eye(2))\g;

    % Actualización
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
fprintf('Lambda      : %.3e\n',lambda);
fprintf('Iteraciones : %d\n',niter);
fprintf('Error final : %.3e\n',err);
fprintf('Residuo     : %.3e\n',res);
fprintf('x           : %.10f\n',solucion(1));
fprintf('y           : %.10f\n',solucion(2));
fprintf('Tiempo      : %.6f s\n',tiempo);

