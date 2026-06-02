clc, clear;

function fxy = f(xm, ym)
  fxy = -2*xm+2*ym-1;
endfunction

function lxy = recta(pendiente, ym, h)
  lxy = ym + h*pendiente;
endfunction

h = 0.1;

x = 0:h:1;
y = 0:h:1;
long_x = length(x);
y(1) = 2;
phi = 0;

for i=2:long_x
  pendiente1 = f(x(i-1), y(i-1))
  recta_aux = recta(pendiente1, y(i-1), h);
  pendiente2 = f(x(i-1), recta_aux);
  phi = (1/2) * (pendiente1 + pendiente2);
  y(i) = recta(phi, y(i-1), h);
endfor

disp(y);
plot(x,y);
