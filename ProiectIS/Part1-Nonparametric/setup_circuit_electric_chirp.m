  %%
% Nume si prenume: Nechita Sebastian Stefan
%

clearvars
clc

%% Magic numbers (replace with received numbers)
m = 7; 
n = 5; 

%% Process data (fixed, do not modify)
a1 = 2*(0.15+(m+n/20)/30)*(1000+n*300);
a2 = (1000+n*300);
b0 = (2.2+m+n)/5.5;

rng(m+10*n)
x0_slx = [(-1)^n*(-m/10-rand(1)*m/5); (-1)^m*(n/20+rand(1)*n/100)];

%% Experiment setup (fixed, do not modify)
Ts = 20/a1/1e4; % fundamental step size
Tfin = 36/a1*10; % simulation duration

gain = 15;
umin = -gain; umax = gain; % input saturation
ymin = -b0*gain/1.8; ymax = b0*gain/1.8; % output saturation

whtn_pow_in = 1e-9*5*(((m-1)*5+n)/5)/2; % input white noise power and sampling time
whtn_Ts_in = Ts*3;
whtn_seed_in = 23341+m+2*n;
q_in = (umax-umin)/pow2(9); % input quantizer (DAC)

whtn_pow_out = 1e-8*5*(((m-1)*8+n)/5)/2; % output white noise power and sampling time
whtn_Ts_out = Ts*5;
whtn_seed_out = 23342-m-2*n;
q_out = (ymax-ymin)/pow2(9); % output quantizer (ADC)

u_op_region = -(m+n/5)/2; % operating point

%% Input setup (can be changed/replaced/deleted)
%wosc=2*pi/Tosc; Tosc=0.028
wf=2*pi/0.028;  %wosc~wf usor de dedus fara identificare completa
fmin=wf/2/pi/2;
fmax=wf/2/pi*30;
Ain=2;

%% Data acquisition (use t, u, y to perform system identification)
out = sim("circuit_electric_chirpR2022b.slx");

t = out.tout;
u = out.u;
y = out.y;

plot(t,u,t,y)
shg

%% System identification
Ay=(-5.12+15.54)/2
Au=2;
K=Ay/Au


wr=pi/(0.0588296-0.0573334)
Ayr=(-3.27+17.39)/2;
Aur=2;
Mr=Ayr/2

r=roots([4*Mr^2,0,-4*Mr^2,0,K^2])

zeta=0.4032;

wn=wr/sqrt(1-2*zeta^2)
%% Validare

A=[0,1; -wn^2,-2*zeta*wn];
B=[0;K*wn^2];
C=[1,0];
D=0;

sys=ss(A,B,C,D)
ysim2=lsim(sys,u,t,[y(1),5500]);

figure
plot(t,u,t,y,t,ysim2);

J=1/sqrt(length(t)*norm(y-ysim2))
eMPN=norm(y-ysim2)/norm(y-mean(y))*100