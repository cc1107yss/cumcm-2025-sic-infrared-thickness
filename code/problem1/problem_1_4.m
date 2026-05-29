%% fit_MDF_Film_10deg.m
% 薄膜干涉模型：空气 / SiC 外延层 / SiC 衬底
% - 介电函数：MDF (声子 + Drude 自由载流子)
% - 入射角：10°
% - 拟合：lsqcurvefit
% - 作图：实验(蓝色曲线，不平滑) + 模型(红色平滑曲线，不显示R^2)
clear; clc;

%% -------------------- 1) 读取实验数据 --------------------
xlsName = 'fj_2.xlsx';
T = readtable(xlsName);         % Sheet1: [波数, 波长, 反射率%]
nu_exp = T{:,1};                % 波数 (cm^-1)
R_exp  = T{:,2} / 100;          % 反射率(%) -> [0,1]
nu_exp = nu_exp(:);
R_exp  = R_exp(:);

% 排序（避免连线回折）
[nu_exp, idx] = sort(nu_exp, 'ascend');
R_exp = R_exp(idx);

%% -------------------- 2) 模型参数（初值与边界） --------------------
% 参数向量 p =
% [eps_inf, nu_TO, nu_LO, gam_TO, gam_LO, ...        % 外延层 声子
%  nu_p_epi, gam_p_epi, ...                          % 外延层 Drude
%  nu_p_sub, gam_p_sub, ...                          % 衬底 Drude
%  d_um]                                             % 外延层厚度(微米)
p0 = [ 6.56,  798,   970,   5,    5, ...
        50,    30, ...
         0,     0, ...
       6.6];                        % 厚度初猜 6.6 μm（可按样品改）

% 合理边界（可根据样品实际收紧/放宽；若本征外延层可把 nu_p_epi, gam_p_epi 收紧到0）
lb = [ 4.0,  780,   940,  0.1,  0.1, ...
         0,     0, ...
         0,     0, ...
       0.1];
ub = [ 9.0,  820,  1000,   50,   50, ...
       500,   500, ...
       500,   500, ...
       50.0];

theta_i_deg = 15;                % 入射角

% lsqcurvefit 目标函数：返回模型在实验点的 R(ν)（列向量）
film_fun = @(p, nu) reflectivity_MDF_film(nu, p, theta_i_deg);

%% -------------------- 3) 拟合：lsqcurvefit --------------------
opts = optimoptions('lsqcurvefit', ...
    'Algorithm','trust-region-reflective', ...
    'Display','iter-detailed', ...
    'MaxFunctionEvaluations', 2e4, ...
    'MaxIterations', 2e3);

[p_fit, R_model_at_exp, residual, exitflag, output] = ...
    lsqcurvefit(film_fun, p0, nu_exp, R_exp, lb, ub, opts); %#ok<ASGLU>

% 在细网格上评估红色平滑曲线
nu_fine    = linspace(min(nu_exp), max(nu_exp), 2000).';
R_fit_fine = film_fun(p_fit, nu_fine);

%% -------------------- 4) 拟合优度（控制台打印） --------------------
[SSE, RMSE, MAE, R2, R2adj] = goodness_of_fit(R_model_at_exp, R_exp, numel(p_fit));

fprintf('\n----- 拟合结束 (exitflag=%d) -----\n', exitflag);
fprintf('eps_inf = %.5f\n',  p_fit(1));
fprintf('nu_TO   = %.4f cm^-1\n', p_fit(2));
fprintf('nu_LO   = %.4f cm^-1\n', p_fit(3));
fprintf('gam_TO  = %.4f cm^-1\n', p_fit(4));
fprintf('gam_LO  = %.4f cm^-1\n', p_fit(5));
fprintf('nu_p_epi= %.4f cm^-1\n', p_fit(6));
fprintf('gam_p_epi=%.4f cm^-1\n', p_fit(7));
fprintf('nu_p_sub= %.4f cm^-1\n', p_fit(8));
fprintf('gam_p_sub=%.4f cm^-1\n', p_fit(9));
fprintf('d       = %.4f um\n',  p_fit(10));
fprintf('SSE     = %.6g\n', SSE);
fprintf('RMSE    = %.6g\n', RMSE);
fprintf('MAE     = %.6g\n', MAE);
fprintf('R^2     = %.6f\n', R2);
fprintf('R^2_adj = %.6f\n', R2adj);

%% -------------------- 5) 作图（实验蓝色曲线 + 模型红色曲线） --------------------
figure('Color','w');
plot(nu_exp, R_exp, '.', 'LineWidth', 0.1); hold on;     % 实验：蓝色曲线（不平滑）
plot(nu_fine, R_fit_fine, 'r--', 'LineWidth', 1.8);        % 模型：红色平滑曲线
xlabel('波数 \nu (cm^{-1})'); ylabel('反射率 R');
legend('实验数据','干涉模型拟合','Location','best');
title(sprintf('空气/SiC外延层/SiC衬底 反射率谱（\\theta_i = %d^\\circ）', theta_i_deg));
grid on; box on;

%% ==================== 子函数：薄膜干涉 + MDF 介电函数 ====================
function R = reflectivity_MDF_film(nu, p, theta_i_deg)
    % --- 解析参数 ---
    eps_inf = p(1);  nu_TO = p(2);  nu_LO = p(3);  gam_TO = p(4);  gam_LO = p(5);
    nu_p_epi = p(6); gam_p_epi = p(7);
    nu_p_sub = p(8); gam_p_sub = p(9);
    d_um     = p(10);

    nu = nu(:);                      % 列向量
    d_cm = d_um * 1e-4;              % μm -> cm
    n0 = 1.0;                        % 空气

    % --- 介电函数（MDF）---
    % 外延层
    eps_epi = eps_inf .* ((nu_LO^2 - nu.^2 - 1i*gam_LO.*nu) ./ ...
                          (nu_TO^2 - nu.^2 - 1i*gam_TO.*nu)) ...
              - (nu_p_epi.^2) ./ (nu.^2 + 1i*gam_p_epi.*nu);
    % 衬底（此处声子参数同外延层，可按需要改为另一套；仅自由载流子不同）
    eps_sub = eps_inf .* ((nu_LO^2 - nu.^2 - 1i*gam_LO.*nu) ./ ...
                          (nu_TO^2 - nu.^2 - 1i*gam_TO.*nu)) ...
              - (nu_p_sub.^2) ./ (nu.^2 + 1i*gam_p_sub.*nu);

    n1 = sqrt(eps_epi);              % 外延层复折射率
    n2 = sqrt(eps_sub);              % 衬底复折射率

    % --- 斜入射 10°：各层折射角 ---
    theta_i = deg2rad(theta_i_deg);
    % Snell: n0*sin(theta_i) = n1*sin(theta1) = n2*sin(theta2)
    theta1 = asin((n0./n1) .* sin(theta_i));
    theta2 = asin((n0./n2) .* sin(theta_i));

    % --- 界面菲涅耳反射系数（s / p）---
    [r01_s, r01_p] = r_s_p(n0, n1, theta_i, theta1);
    [r12_s, r12_p] = r_s_p(n1, n2, theta1, theta2);

    % --- 薄膜相位：β = 2π * ν * n1 * d * cos(theta1) ---
    beta = 2*pi .* nu .* n1 .* cos(theta1) .* d_cm;
    r01 = 0.5*(abs(r01_s).^2 + abs(r01_p).^2);
    r12 = 0.5*(abs(r12_s).^2 + abs(r12_p).^2);
    R = abs(r01+(1-r01.^2).*r12.*exp(2i*beta));
    R = real(R(:));
end

function [r_s, r_p] = r_s_p(n1, n2, th1, th2)
    % 菲涅耳振幅反射系数（允许复数角度/折射率）
    r_s = (n1.*cos(th1) - n2.*cos(th2)) ./ (n1.*cos(th1) + n2.*cos(th2));
    r_p = (n2.*cos(th1) - n1.*cos(th2)) ./ (n2.*cos(th1) + n1.*cos(th2));
end

%% ==================== 子函数：拟合优度（控制台打印） ====================
function [SSE, RMSE, MAE, R2, R2adj] = goodness_of_fit(yfit, yobs, pcount)
    yfit = yfit(:); yobs = yobs(:);
    res  = yfit - yobs;
    SSE  = sum(res.^2);
    RMSE = sqrt(mean(res.^2));
    MAE  = mean(abs(res));
    ybar = mean(yobs);
    SST  = sum((yobs - ybar).^2);
    R2   = 1 - SSE / max(eps, SST);
    n    = numel(yobs);
    R2adj = 1 - ( (SSE/(n - pcount)) / max(eps, (SST/(n - 1))) );
end
