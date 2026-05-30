function practica
  clc,clear;
  D = [10, 0, 0, 0; 0, 20, 0, 0; 0, 0, 20, 0; 0,0,0,10];
  B = [0,-5,0,0;-5,0,-5,0;0,-5,0,0;0,0,-5,0];
  n = 4;
  A = D+B;
  xk = [-1;2;2;-1];
  xk = xk ./ norm (xk,inf);
  tolerancia = 0.0001;
  invA = inv(A)
  eig(invA)

  do
    xk1 = invA*xk;
    xk1norm = xk1 ./ norm(xk1,inf);
    lambda = xk1 ./ xk;
    error = max(abs(invA*xk1norm-min(lambda)*xk1norm))
    xk = xk1norm;
    disp(xk);
  until error < tolerancia
end
