clc, clear;

function fxy = f(xm, ym)
  fxy = -2*xm+2*ym-1;
endfunction

function lxy = recta(pendiente, ym, h)
  lxy = ym + h*pendiente;
endfunction

h = 0.1;

x=0:h:1;
long_x = length(x);

y = zeros(1,long_x);
y(1) = 2;

for i=2:long_x
  pendiente = f(x(i-1), y(i-1));
  y(i) = recta(pendiente, y(i-1), h);
endfor

disp(y);
plot(x,y);
