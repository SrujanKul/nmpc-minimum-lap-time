
% Vehicle: 2012-13 F1 car, Perantoni & Limebeer (2014) 

clc ;
clear all;
close all;

% general
g   = 9.81;    
rho = 1.2;     
 
% mass and geometry
m   = 660;      
Iz  = 450;      
lf  = 1.8;      
lr  = 1.6;      
L   = lf + lr; 
h   = 0.3;      
 
% steering
steer_ratio = 10;   % steering wheel angle / road-wheel angle
SW_lock = 250;
 
% aero and rolling resistance
A   = 1.5;              
Cd  = 0.9;              
Cl  = 3.0;              
Clf = Cl*1.5/L;         
Clr = Cl*1.9/L;         
fr  = 0.010;            
 
% simulation
dt     = 1e-3;  % [s] fixed step (ode4)
t_stop = 130;     % [s]
 
