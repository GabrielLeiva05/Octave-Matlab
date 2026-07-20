%EJERCICIO INTEGRADOR 4 con figura 3

clc, clear;

function rdo = g(t)
  td = 1;

  if (t<td/2)
    rdo = (2*t)/td;
  elseif (t<td)
    rdo = 2-(2*t)/td;
  else
    rdo = 0;
  endif
endfunction

function rdo = derivada(delta, vector)
  N = length(vector);
  rdo = zeros(1,N);

  for i=1:N
    if (i==1)
      rdo(i) = (-3*vector(i)+4*vector(i+1)-vector(i+2))/(2*delta);
    elseif (i==N)
      rdo(i) = (3*vector(i)-4*vector(i-1)+vector(i-2))/(2*delta);
    else
      rdo(i) = (vector(i+1)-vector(i-1))/(2*delta);
    endif
  endfor
endfunction

function rdo = integral_sc(delta, vector)
  N = length(vector);
  rdo = vector(1)+vector(end);

  for i=2:N-1
    if (mod(i,2)==0)
      rdo += 4*vector(i);
    else
      rdo += 2*vector(i);
    endif
  endfor
  rdo *= delta/3;
endfunction

dt = 0.001;
t = 0:dt:4;
len_t = length(t);

%Datos
EA = 210000;
L = 50000;
pA = 8E-9;
ML = 1.02E-2;

dx = L/5;

K = (EA/(dx)^2)*[2 -1 0 0 0;
                 -1 2 -1 0 0;
                 0 -1 2 -1 0;
                 0 0 -1 2 -1;
                 0 0 1 -4 3];

M = [pA 0 0 0 0;
     0 pA 0 0 0;
     0 0 pA 0 0;
     0 0 0 pA 0;
     0 0 0 0 ((2*ML)/dx)];

b = (EA/(dx)^2)*[10;0;0;0;0];

inv_M = inv(M);

%Calculamos u0, udd0 y u_ant
u0 = zeros(5,1);
udd0 = inv_M*(g(t(1))*b-K*u0);
u_ant = u0+((dt^2)/2)*udd0;

%Calculamos G, D y H
G = inv_M;
D = G*(2*M-(dt^2)*K);
H = G*(-M);

%Preparamos el bucle
u_sig = zeros(5,len_t);
u_sig(:,1) = u0;

for i=2:len_t
  f = (dt^2)*G*b*g(t(i-1));
  u_sig(:,i) = f+D*u_sig(:,i-1)+H*u_ant;
  u_ant = u_sig(:,i-1);
endfor

%Obtenemos los valores de u

ts = (3/dt)+1;
u = [10*g(t(ts));u_sig(:,ts)];

disp("Los valores de u son: ");
disp(u);

%Calculamos la derivada de UL
UL = u_sig(5,:);

v = derivada(dt,UL);

figure(1)
plot(UL,v);

%Integramos u respecto a dx
ud0 = derivada(dx,u);
ud02 = ud0.^2;
I = integral_sc(dx,ud02);

disp("La integral es: ");
disp(I);
