%EJERCICIO INTEGRADOR 4

clc, clear;

function rdo = g(t)
  td = 1;

  if (t<td)
    rdo = ((4*t)/td)*(1-(t/td));
  else
    rdo = 0;
  endif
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

%Construimos u0, udd0 y u_ant
u0 = zeros(5,1);

udd0 = inv_M*(g(t(1))*b-K*u0);
u_ant = u0 + ((dt^2)/2)*udd0;

%Construimos G, D y H
G = inv_M;
D = G*(2*M-(dt^2)*K);
H = G*(-M);

%Preparamos el bucle
u_sig = zeros(5, len_t);
u_sig(:,1) = u0;

for i=2:len_t
  f = (dt^2)*G*b*g(t(i-1));
  u_sig(:,i) = f+D*u_sig(:,i-1)+H*u_ant;
  u_ant = u_sig(:,i-1);
endfor

%Obtenemos los valores en ts = 3
ts = (3/dt)+1;

u = [10*g(t(ts));u_sig(:,ts)];

disp("Los valores de u son: ");
disp(u);

%Calculamos la derivada
v = zeros(1,len_t);
uL = u_sig(5,:);

for i=1:len_t
  if (i==1)
    v(i) = (1/(2*dt))*(-3*uL(i)+4*uL(i+1)-uL(i+2));
  elseif (i==len_t)
    v(i) = (1/(2*dt))*(3*uL(i)-4*uL(i-1)+uL(i-2));
  else
    v(i) = (uL(i+1)-uL(i-1))/(2*dt);
  endif
endfor

figure(1)
plot(uL,v);

%Derivo u para integrar despues
ud0 = zeros(1,length(u));

for i=1:length(u)
  if (i==1)
    ud0(i) = (1/(2*dx))*(-3*u(i)+4*u(i+1)-u(i+2));
  elseif (i==length(u))
    ud0(i) = (1/(2*dx))*(3*u(i)-4*u(i-1)+u(i-2));
  else
    ud0(i) = (u(i+1)-u(i-1))/(2*dx);
  endif
endfor

ud02 = ud0.^2;

%Integramos
I = ud02(1)+ud02(end);

for i=2:length(u)-1
  if (mod(i,2)==0)
    I += 4*ud02(i);
  else
    I += 2*ud02(i);
  endif
endfor

I *= dx/3;

disp("La integral es: ");
disp(I);


