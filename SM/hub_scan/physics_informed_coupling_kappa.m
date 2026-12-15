function [A_list, chi_real_array] = physics_informed_coupling_kappa(M, chis, kappa)
    % Target chi list
    % kappa: coupling strength; matrix entries are 0 or kappa (e.g. 0.3,0.5,0.8,1.0,1.5,2.0)
    if nargin < 3
        kappa = 1;
    end
    A_list = cell(numel(chis),1);
    chi_real_array = zeros(numel(chis),1);
    for k = 1:numel(chis)
        A_list{k} = inv_fun(M, chis(k), kappa);
        chi_real_array(k) = nnz(triu(A_list{k},1)) / (M*(M-1)/2);
        fprintf('chi target = %.3f, chi actual = %.4f\n', chis(k), chi_real_array(k));
    end
end

function A = inv_fun(M, chi, kappa)
    % N_i = c/M_i
    % M = 24;
    % chi = 0.4;
    t = 0;
    for i = 1:M-1
       t = t+1/i;
    end
    c = chi*M*(M-1)*0.5/t;
    
    N_array = zeros(1,M);
    for i = 1:M-1
       N_array(i) = min(M-1, round(c/i));
    end
    % chi_real = sum(N_array)/M/(M-1)*2;
    A = zeros(M,M);
    for i = 1:M-1
        rows = (M - N_array(i) + 1) : M;
        rows(rows == i) = [];
        A(rows, i) = kappa;
    end
    A = max(A, A');   % symmetrize; keeps entries strictly 0 or kappa
    A(1:M+1:end) = 0;
end

