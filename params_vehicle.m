% 2012-13 F1 car, Perantoni & Limebeer (2014)
clc; clear all; close all;

g   = 9.81;
rho = 1.2;

m   = 660;
Iz  = 450;
lf  = 1.8;
lr  = 1.6;
L   = lf + lr;
h   = 0.3;

steer_ratio = 10;       % steering wheel / road wheel
SW_lock     = 250;      % [deg]

A   = 1.5;
Cd  = 0.9;
Cl  = 3.0;
Clf = Cl*1.5/L;
Clr = Cl*1.9/L;
fr  = 0.010;

dt     = 1e-3;
t_stop = 130;
