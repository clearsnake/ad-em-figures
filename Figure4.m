% FIGURE 4
%
% We run many simulations of the adaptive, tamed, and implicit EM method
% for the test SDE:
%
%    dI_t = [(lambda / N)(N - I_t)I_t - (b + gamma)I_t ] dt 
%           + [(lambda / N)(N - I_t)I_t + (b + gamma)I_t ]^0.5 dW_t,   
%                                                          I(0) = 1
%
% and get the average error at time T and error of maximum value reached
% over the whole run, with I_t clamped between 0 and N.

clear all;

% Set parameters for number of runs to average over and number of levels
numruns = 500;
L = 5;
T = 1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%% - Run method - %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Preallocate result arrays
AvgAdaptiveenderr = zeros(1, L);
AvgAdaptivemaxerr = zeros(1, L);

AvgTamedenderr = zeros(1, L);
AvgTamedmaxerr = zeros(1, L);

AvgImplicitenderr = zeros(1, L);
AvgImplicitmaxerr = zeros(1, L);

AvgEulerenderr = zeros(1, L);
AvgEulermaxerr = zeros(1, L);

avgadsteps = zeros(1, L);
uniformsteps = zeros(1,L);

% Outer loop over different l values
for l = 1:L   

    % Initialise error array for level

    % Adaptive error arrays
    Xadenderr = zeros(1, numruns);
    Xadmaxerr = zeros(1, numruns);

    % Tamed error arrays
    Xtaenderr = zeros(1, numruns);
    Xtamaxerr = zeros(1, numruns);

    % Implicit error arrays
    Ximenderr = zeros(1, numruns);
    Ximmaxerr = zeros(1, numruns);

    % Euler error arrays
    Xeuenderr = zeros(1, numruns);
    Xeumaxerr = zeros(1, numruns);

    % Number of uniform steps
    N = 2^(4+l);

    % Store uniform steps by level
    uniformsteps(l) = N;

    % Initialise array for adaptive steps by level
    adsteps = zeros(1,numruns);

    % Loop many runs
    for n = 1:numruns
        % Run adaptive EM function
        [Xadcvals Xadfvals nSteps] = adem(l,T);

        % Run tamed EM function
        [Xtafvals Xtacvals] = ta(N,l,T);

        % Run implicit EM function
        [Ximfvals Ximcvals] = im(N,l,T);

        % Run standard EM function
        [Xeufvals Xeucvals] = eu(N,l,T);

        % Store error for this run

        % Adaptive end and max error
        Xadenderr(n) = abs(Xadcvals(end) - Xadfvals(end));
        Xadmaxerr(n) = abs(max(Xadcvals) - max(Xadfvals));

        % Tamed end and max error
        Xtaenderr(n) = abs(Xtacvals(end) - Xtafvals(end));
        Xtamaxerr(n) = abs(max(Xtacvals) - max(Xtafvals));

        % Implicit end and max error
        Ximenderr(n) = abs(Ximcvals(end) - Ximfvals(end));
        Ximmaxerr(n) = abs(max(Ximcvals) - max(Ximfvals));

        % Euler end and max error
        Xeuenderr(n) = abs(Xeucvals(end) - Xeufvals(end));
        Xeumaxerr(n) = abs(max(Xeucvals) - max(Xeufvals));

        % Store adaptive steps for this run
        adsteps(n) = nSteps;

        l
        n
    end

    % Average adaptive steps for all runs
    avgadsteps(l) = mean(adsteps);

    % Compute average error for current l

    % Adaptive end and max error
    AvgAdaptiveenderr(l) = mean(Xadenderr);
    AvgAdaptivemaxerr(l) = mean(Xadmaxerr);

    % Tamed end and max error
    AvgTamedenderr(l) = mean(Xtaenderr);
    AvgTamedmaxerr(l) = mean(Xtamaxerr);

    % Implicit end and max error
    AvgImplicitenderr(l) = mean(Ximenderr);
    AvgImplicitmaxerr(l) = mean(Ximmaxerr);

    % Euler end and max error
    AvgEulerenderr(l) = mean(Xeuenderr);
    AvgEulermaxerr(l) = mean(Xeumaxerr);

end

%%%%%%%%%%%%%%%%%%%%%%%% - Plot error for each l - %%%%%%%%%%%%%%%%%%%%%%%%


figure;
loglog(uniformsteps, AvgTamedenderr, 'b-+','linewidth',2); hold on;
loglog(uniformsteps, AvgImplicitenderr,'r--o','linewidth',2); hold on;
loglog(avgadsteps, AvgAdaptiveenderr,'k--*','linewidth',2); hold on;
loglog(avgadsteps, AvgEulerenderr,'g--square','linewidth',2);
grid on;
title('Error at time T',Interpreter="latex");
xlabel('Number of steps',Interpreter="latex");
ylabel('Error',Interpreter="latex");
legend('Tamed', 'Implicit','Adapted','Explicit',Interpreter="latex");
fontsize(24,"points")

figure;
loglog(uniformsteps, AvgTamedmaxerr, 'b-+','linewidth',2); hold on;
loglog(uniformsteps, AvgImplicitmaxerr,'r--o','linewidth',2); hold on;
loglog(avgadsteps, AvgAdaptivemaxerr,'k--*','linewidth',2); hold on;
loglog(avgadsteps, AvgEulermaxerr,'g--square','linewidth',2);
grid on;
title('Error in sup norm',Interpreter="latex");
xlabel('Number of steps',Interpreter="latex");
ylabel('Error',Interpreter="latex") ;
legend('Tamed', 'Implicit','Adapted','Explicit',Interpreter="latex");
fontsize(24,"points")

%%%%%%%%%%%%% - Coefficient functions and adaptive timestep - %%%%%%%%%%%%%

%-Adaptive Euler-Maruyama function-----------------------------------------
function [Xadcvals Xadfvals nSteps] = adem(l,T)

% Initialise time and state
t  = 0;
tf = t;
tfvals = [];
tfvals(end+1) = tf;
tc = t;
tcvals = [];
tcvals(end+1) = tc;
nSteps = 0;

hf = 0;
hc = hf;

% Initial values
Xadf = 1;
Xadfvals = [];
Xadc = 1;
Xadcvals = [];

dWf = 0;
dWc = dWf;

while any(t<T)
    told = t;
    t  = min(tf,tc);

    dW = sqrt(t-told)*randn;

    dWf = dWf + dW;
    dWc = dWc + dW;

    if t==tf
        Xadf = Xadf + drift(Xadf)*hf + diffusion(Xadf)*dWf;
        % Clamp Xadf between 0 and 100
        Xadf = max(0, min(100, Xadf));
        hf = min(dt(Xadf,l),T-tf);
        tf = min(tf + hf, T);
        dWf = 0;
        Xadfvals(end+1) = Xadf;
        tfvals(end+1) = tf;
    end

    if t==tc
        nSteps = nSteps + 1;
        Xadc = Xadc + drift(Xadc)*hc + diffusion(Xadc)*dWc;
        % Clamp Xadc between 0 and 100
        Xadc = max(0, min(100, Xadc));
        hc = min(dt(Xadc,l-1),T-tc);
        tc = min(tc + hc, T);
        dWc = 0;
        Xadcvals(end+1) = Xadc;
        tcvals(end+1) = tc;
    end
end

end

function [Ximfvals Ximcvals] = im(N,l,T)

    % Time step sizes
    Nc = N / 2;
    dtf = T / N;
    dtc = T / Nc;

    % Brownian increments
    dWf = sqrt(dtf) * randn(1, N);
    dWc = dWf(1:2:end) + dWf(2:2:end);

    % Initial values
    Xf = 1;
    Xc = 1;
    Ximfvals = zeros(1, N);
    Ximcvals = zeros(1, Nc);

    % Fine path
    for n = 1:N
        Xf = imstep(Xf, dtf, dWf(n));
        Ximfvals(n) = Xf;
    end

    % Coarse path
    for n = 1:Nc
        Xc =imstep(Xc, dtc, dWc(n));
        Ximcvals(n) = Xc;
    end
end

% Implicit Euler using fsolve
function X_next = imstep(X_prev, dt, dW)

    gX_prev = diffusion(X_prev);  % explicit part

    F = @(X) X - X_prev - dt * drift(X) - dW * gX_prev;

    % fsolve options
    opts = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', 1e-10);

    X_next = fsolve(F, X_prev, opts);
    % Clamp X_next between 0 and 100
    X_next = max(0, min(100, X_next));
end

%-Tamed Euler function-----------------------------------------------------

function [Xtafvals Xtacvals] = ta(N,l,T)

Nc = N/2;
dtuf = T/N;
dtuc = T/Nc;
dWf = sqrt(dtuf) * randn(1, N);
dWc = dWf(1:2:end) + dWf(2:2:end);

% Tamed Euler fine path
Xtaf = 1;
Xtafvals = zeros(1, N);
for n = 1:N
    Xtaf = Xtaf + ((dtuf*drift(Xtaf)) / (1+dtuf*abs(drift(Xtaf)))) + diffusion(Xtaf) * dWf(n);
    % Clamp Xtaf between 0 and 100
    Xtaf = max(0, min(100, Xtaf));
    Xtafvals(n) = Xtaf;
end

% Tamed Euler coarse path
Xtac = 1;
Xtacvals = zeros(1, Nc);
for n = 1:Nc
    Xtac = Xtac + ((dtuc*drift(Xtac)) / (1+dtuc*abs(drift(Xtac)))) + diffusion(Xtac) * dWc(n);
    % Clamp Xtac between 0 and 100
    Xtac = max(0, min(100, Xtac));
    Xtacvals(n) = Xtac;
end

end

%-Explicit Euler-Maruyama function-----------------------------------------

function [Xeufvals Xeucvals] = eu(N,l,T)

Nc = N/2;
dtuf = T/N;
dtuc = T/Nc;
dWf = sqrt(dtuf) * randn(1, N);
dWc = dWf(1:2:end) + dWf(2:2:end);

% Tamed Euler fine path
Xeuf = 1;
Xeufvals = zeros(1, N);
for n = 1:N
    Xeuf = Xeuf + drift(Xeuf)*dtuf + diffusion(Xeuf) * dWf(n);
    % Clamp Xtaf between 0 and 100
    Xeuf = max(0, min(100, Xeuf));
    Xeufvals(n) = Xeuf;
end

% Tamed Euler coarse path
Xeuc = 1;
Xeucvals = zeros(1, Nc);
for n = 1:Nc
    Xeuc = Xeuc + drift(Xeuc)*dtuc + diffusion(Xeuc) * dWc(n);
    % Clamp Xtac between 0 and 100
    Xeuc = max(0, min(100, Xeuc));
    Xeucvals(n) = Xeuc;
end

end

%-Drift function-----------------------------------------------------------
function v = drift(q)
%v = q-q.^3;
%v = -q.^3;
beta = 1;
b = 0.25;
N = 100;
g = 0.25;
v = (beta / N)*q*(N-q)-(b+g)*q;

end

%-Diffusion function-------------------------------------------------------
function w = diffusion(q)
%w = 1;
%w = q;
beta = 1;
b = 0.25;
N = 100;
g = 0.25;
w = sqrt((beta / N)*q*(N-q)+(b+g)*q);

end

%-Adaptive timestep--------------------------------------------------------
function h = dt(q,l)
beta = 1;
b = 0.25;
N = 100;
g = 0.25;
w = sqrt((beta / N)*q*(N-q)+(b+g)*q);
h = 0.5^(l+5) * max(1,(abs(q))) / (1 + abs(w));

end