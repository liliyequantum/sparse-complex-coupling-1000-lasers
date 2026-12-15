function ave_S = kuramoto_calculateSpatialCoherence_complex(detuning, K_complex, alpha, tau)
% kuramoto_calculateSpatialCoherence_complex
%
% Fitness-function wrapper that lets the complex coupling-matrix GA optimizer
% (ga_complex_small.m) score a candidate coupling matrix on the
% Sakaguchi-Kuramoto phase model instead of the Lang-Kobayashi laser DDE.
%
% It exposes the SAME interface as the laser fitness functions
% (diode_/vcsel_calculateSpatialCoherence_complex) so the GA can call it
% through the existing laser_type switch with no other change to the loop.
%
% Inputs:
%   detuning  : M x 1 real vector, natural-frequency disorder [rad/ns].
%               kuramoto_orderParameter() de-means this internally.
%   K_complex : M x M complex coupling matrix from the GA.
%               NOTE: kuramoto_orderParameter() uses A = |K| and symmetrizes,
%               so ONLY the amplitude of K affects the score. The phase of K
%               is ignored (see "Sakaguchi phase" note in the GA comments).
%   alpha     : accepted for signature compatibility, UNUSED for Kuramoto.
%   tau       : accepted for signature compatibility, UNUSED for Kuramoto.
%
% Output:
%   ave_S : scalar in [0,1], time-averaged Kuramoto order parameter <r>
%           over the second half of the run. 1 = perfect phase locking.
%
% Requires: kuramoto_orderParameter.m on the MATLAB path.

    theta_init = [];   % [] -> kuramoto_orderParameter uses zeros(M,1) default

    % We only need the time-averaged order parameter (4th output).
    [~, ~, ~, ave_r] = kuramoto_orderParameter(detuning, K_complex, theta_init);

    ave_S = ave_r;
end
