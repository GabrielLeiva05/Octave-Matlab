clc, clear;

function fxy = f(xm, ym)
  fxy = -2*xm+2*ym-1;
endfunction

function lxy = recta(pendiente, ym, h)
  lxy = ym + h*pendiente;
endfunction

h = 0.1;
x = 0:h:1;
long_x = length(x);
y = 0:h:1;
y(1) = 2;

for i=2:long_x
  pendiente = f(x(i-1), y(i-1));
  x_aux = x(i-1) + (h/2);
  y_aux = y(i-1) + (h/2)*pendiente;
  pendiente_centro = f(x_aux, y_aux);
  y(i) = recta(pendiente_centro, y(i-1), h);
endfor

disp(y);
plot(x,y);
