clc, clear;

h= 0.5;

x = 0:h:3;
u = [167, 176, 201, 241, 291, 347, 400];

long_x = length(x);

derivadas = zeros(1, long_x);

for i=1:long_x
  if (i == 1)
    derivadas(i) = (1/(2*h))*(-3*u(i)+4*u(i+1)-u(i+2));
  elseif (i == long_x)
    derivadas(i) = (1/(2*h))*(3*u(i)-4*u(i-1)+u(i-2));
  else
    derivadas(i) = (1/(2*h))*(u(i+1)-u(i-1));
  endif
endfor

disp(derivadas);

derivadas_seg = zeros(1,long_x);

for i=1:long_x
  if (i == 1)
    derivadas_seg(i) = (1/(h^2))*(2*u(i)-5*u(i+1)+4*u(i+2)-u(i+3));
  elseif (i == long_x)
    derivadas_seg(i) = (1/(h^2))*(2*u(i)-5*u(i-1)+4*u(i-2)-u(i-3));
  else
    derivadas_seg(i) = (1/(h^2))*(u(i+1)-2*u(i)+u(i-1));
  endif
endfor

disp(derivadas_seg);

funcion = 2*pi*x.*derivadas_seg

long_funcion = length(funcion);

I = funcion(1)+funcion(long_funcion);
suma_parcial = 0;

for i=2:long_funcion-1
  suma_parcial += 2*funcion(i);
endfor

I += suma_parcial;
I = (h/2)*I;

disp(I);
