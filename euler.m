clc,clear;

function fxy = f(x,y)
  fxy = 2*y-2*x-1;
endfunction

function lx = recta(fxy,h,y)
  lx = y + h*fxy;
endfunction

h = 0.1;
x = 0:h:1;
y = 0:h:1;
y(1) = 2;
longx = length(x);

for i = 2:longx
  pendiente = f(x(i-1),y(i-1));
  y(i) = recta(pendiente,h,y(i-1));
endfor

disp(y);
yexacto = e.^(2*x) .+ x +1;
plot(x,yexacto, x, y);
