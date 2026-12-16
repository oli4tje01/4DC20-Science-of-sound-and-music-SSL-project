clear; clc; close all;

c = 343; % Air speed [m/s]
fs = 100e3; % Sampling freqency [Hz] for now arbitray. since we sample up to 20kHz? because of samepling we should have it at least be 2x as much.


% microphones
a=1;
mics = get_mics2(a);


%True sources for intitial testing x,y,z,freq[Hz] 
% (We could add some 3d matrix loop later to test thousends of positions)
sources = [
    0.30,  0.35, -0.20,   400;   
    0.80, -0.50,  0.40,   400;   
    1.80,  1.20,  1.15,   400;   
    1.00,  0.60,  0.40,  1500;
];

%% Helper functions

%get mics araay at a cetain a[m] value
function mics = get_mics(a)
    z_val = sqrt(2/3) *a;
    r_xy = (1/sqrt(3)) *a;

    mics = [
        0,      0,      z_val;       %M1
    -0.5*r_xy,  -0.5*a,  0;      %M2    
    r_xy,       0,       0;         %M3
    -0.5*r_xy,  0.5*a,   0;         %M4
    0,          0,      -z_val;     %M5
    ];
end


function mics = get_mics2(a)


    mics = [
        0,      0,      0;       %M1
        a,      a,      a;       %M2
        a,      -a,    -a;      %M3   
       -a,      a,     -a;         %M4
        -a,     -a,     a;         %M5
    ];
end
