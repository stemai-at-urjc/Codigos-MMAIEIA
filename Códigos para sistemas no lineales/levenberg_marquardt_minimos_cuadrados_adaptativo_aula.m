%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Método de Levenberg-Marquardt adaptativo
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
%% Parámetros
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tol  = 1e-8;
nmax = 100;

p = % Semilla inicial. Rellenar

lambda = 1e-2;
lambda_min = 1e-12;
lambda_max = 1e12;

fact_dec = 10;    % disminución
fact_inc = 10;    % aumento

err   = inf;
niter = 0;

historial = zeros(2,nmax);
hist_lambda = zeros(1,nmax);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Levenberg-Marquardt adaptativo
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic

while err > tol && niter < nmax

    Fk = Ffun(p(1),p(2));
    Jk = Jfun(p(1),p(2));

    phi_old = 0.5*norm(Fk)^2;

    A = Jk'*Jk;
    g = Jk'*Fk;

    % Paso LM
    d = -(A + lambda*eye(length(p))) \ g;

    p_trial = p + d;

    F_trial = Ffun(p_trial(1),p_trial(2));

    phi_new = 0.5*norm(F_trial)^2;

    % Aceptación / rechazo del paso

    if phi_new < phi_old

        p = p_trial;

        lambda = max(lambda/fact_dec,lambda_min);

        err = norm(d);

        niter = niter + 1;

        historial(:,niter) = p;
        hist_lambda(niter) = lambda;

    else

        lambda = min(lambda*fact_inc,lambda_max);

    end

end

tiempo = toc;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Resultados
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Fk = Ffun(p(1),p(2));

fprintf('\nRESULTADOS\n');
fprintf('---------------------------\n');
fprintf('Iteraciones      : %d\n',niter);
fprintf('Lambda final     : %.3e\n',lambda);
fprintf('Error final      : %.3e\n',err);
fprintf('Residuo final    : %.3e\n',norm(Fk));
fprintf('x                : %.10f\n',p(1));
fprintf('y                : %.10f\n',p(2));
fprintf('Tiempo           : %.6f s\n',tiempo);