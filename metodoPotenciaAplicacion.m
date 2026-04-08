function main
  clc, clear;

  A = [0.3,0.5,0.1;0.6,0.6,0;0,0.3,0.5];
  x0 = [1;1;1];
  tolerancia = 0.0001;
  x0 = x0 / norm(x0,inf);
  error=1;
  iteraciones = 0;

  while error>tolerancia

    xnuevo = A*x0;
    xnuevon = xnuevo / norm(xnuevo, inf);
    iteraciones++;
    lambda=xnuevo./x0;
    error=max(abs(A*xnuevon-max(lambda)*xnuevon));
    x0=xnuevon;
  end
  printf('EL valor de lambda asociado es: %f\n', max(lambda));
  printf('El autovector es: \n');
  disp(x0);
  printf('La cantidad de iteraciones es: %d\n', iteraciones);
endfunction
