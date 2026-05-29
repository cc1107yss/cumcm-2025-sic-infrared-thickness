%% plot_Si_DrudeFilm_10deg.m
% 用 Drude + eps_inf 模型绘制 Si 外延层红外反射率曲线
% 结构：空气 / Si 外延层 / Si 衬底（半无限）
% 含斜入射与薄膜干涉（Fabry-Perot）
% 入射角：10°
% 频率单位：波数 nu (cm^-1)

clear; clc;

%% -------------------- 1) 频率范围 --------------------
nu = linspace(400, 4000, 20000).';   % 波数范围 (cm^-1)，按需调整

%% -------------------- 2) 硅参数（建议） --------------------
% 高频介电常数（背景）：Si ~ 11.7（也可用无载流子 n(λ)^2 替代）
eps_inf = 11.7;

% ====== 方式 A：直接给 Drude 参数（同单位：cm^-1）======
% 例：外延层掺杂较高，衬底较低（示意值）
nu_p_epi  = 100;    % 等离子频率（cm^-1）
gam_p_epi =  20;    % 阻尼（cm^-1）
nu_p_sub  =  10;    % 衬底较弱的 Drude（可设为 0 表示忽略）
gam_p_sub =   5;

% ====== 方式 B：从载流子浓度/迁移率换算（如需，用下面两行替换上面四个量）======
% 例（电子主导）：N=1e19 cm^-3, mu=200 cm^2/Vs, m* = 0.26 m0
% [nu_p_epi,  gam_p_epi] = drude_from_N_mu(1e19, 200, 0.26);   % 外延层
% [nu_p_sub,  gam_p_sub] = drude_from_N_mu(1e17, 500, 0.26);   % 衬底

% 外延层厚度
d_um = 11;               % μm（可改）

% 入射角
theta_i_deg = 10;         % °

%% -------------------- 3) 计算反射率（未偏振） --------------------
R_theory = reflectivity_Si_Drude_film(nu, eps_inf, ...
    nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, d_um, theta_i_deg);
R_theory_1 = reflectivity_Si_Drude_film_1(nu, eps_inf, ...
    nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, d_um, theta_i_deg);

%% -------------------- 4) 绘图 --------------------
figure('Color','w'); hold on 
plot(nu, R_theory, 'b--', 'LineWidth', 1.8);
plot(nu, R_theory_1, 'r-', 'LineWidth', 1.8);
xlabel('波数 \nu (cm^{-1})'); ylabel('反射率 R');
title(sprintf('Si 外延层反射率谱 (空气/外延层/衬底, \\theta_i = %d^\\circ)', theta_i_deg));
grid on; box on;

%% ==================== 子函数：薄膜干涉 + Drude 介电函数 ====================
function R = reflectivity_Si_Drude_film(nu, eps_inf, ...
    nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, d_um, theta_i_deg)

    % 输入：
    % nu           : 波数列向量 (cm^-1)
    % eps_inf      : 高频介电常数（背景）
    % nu_p_*,gam_* : Drude 参数（等离子频率、阻尼；单位均为 cm^-1）
    % d_um         : 外延层厚度 (um)
    % theta_i_deg  : 入射角 (deg)

    nu   = nu(:);                 % 列向量
    d_cm = d_um * 1e-4;           % μm -> cm
    n0   = 1.0;                   % 空气

    % --- 介电函数（Si：eps = eps_inf - nu_p^2 / (nu^2 + i*gam*nu)）---
    eps_epi = eps_inf - (nu_p_epi.^2) ./ (nu.^2 + 1i*gam_p_epi.*nu);
    eps_sub = eps_inf - (nu_p_sub.^2) ./ (nu.^2 + 1i*gam_p_sub.*nu);

    n1 = sqrt(eps_epi);           % 外延层复折射率
    n2 = sqrt(eps_sub);           % 衬底复折射率

    % --- 斜入射：各层折射角（允许复数角，适配吸收/全反）---
    theta_i = deg2rad(theta_i_deg);
    theta1  = asin((n0./n1) .* sin(theta_i));
    theta2  = asin((n0./n2) .* sin(theta_i));

    % --- 菲涅耳反射系数（界面 0/1 与 1/2），s 与 p 偏振 ---
    [r01_s, r01_p] = r_s_p(n0, n1, theta_i, theta1);
    [r12_s, r12_p] = r_s_p(n1, n2, theta1, theta2);

    % --- 薄膜相位厚度（以波数计：beta = 2π * nu * n * cosθ * d(cm)）---
    beta = 2*pi .* nu .* n1 .* cos(theta1) .* d_cm;
    r01 = 0.5*(abs(r01_s).^2 + abs(r01_p).^2);
    r12 = 0.5*(abs(r12_s).^2 + abs(r12_p).^2);
    R = abs(r01+(1-r01.^2).*r12.*exp(2i*beta));
    R = real(R(:));
end

function R_1 = reflectivity_Si_Drude_film_1(nu, eps_inf, ...
    nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, d_um, theta_i_deg)

    % 输入：
    % nu           : 波数列向量 (cm^-1)
    % eps_inf      : 高频介电常数（背景）
    % nu_p_*,gam_* : Drude 参数（等离子频率、阻尼；单位均为 cm^-1）
    % d_um         : 外延层厚度 (um)
    % theta_i_deg  : 入射角 (deg)

    nu   = nu(:);                 % 列向量
    d_cm = d_um * 1e-4;           % μm -> cm
    n0   = 1.0;                   % 空气

    % --- 介电函数（Si：eps = eps_inf - nu_p^2 / (nu^2 + i*gam*nu)）---
    eps_epi = eps_inf - (nu_p_epi.^2) ./ (nu.^2 + 1i*gam_p_epi.*nu);
    eps_sub = eps_inf - (nu_p_sub.^2) ./ (nu.^2 + 1i*gam_p_sub.*nu);

    n1 = sqrt(eps_epi);           % 外延层复折射率
    n2 = sqrt(eps_sub);           % 衬底复折射率

    % --- 斜入射：各层折射角（允许复数角，适配吸收/全反）---
    theta_i = deg2rad(theta_i_deg);
    theta1  = asin((n0./n1) .* sin(theta_i));
    theta2  = asin((n0./n2) .* sin(theta_i));

    % --- 菲涅耳反射系数（界面 0/1 与 1/2），s 与 p 偏振 ---
    [r01_s, r01_p] = r_s_p(n0, n1, theta_i, theta1);
    [r12_s, r12_p] = r_s_p(n1, n2, theta1, theta2);

    % --- 薄膜相位厚度（以波数计：beta = 2π * nu * n * cosθ * d(cm)）---
    beta = 1.5*pi .* nu .* n1 .* cos(theta1) .* d_cm;

    % --- 多光束干涉的等效反射振幅（Airy 形式）---
    r_s = (r01_s + r12_s .* exp(2i*beta)) ./ (1 + r01_s.*r12_s .* exp(2i*beta));
    r_p = (r01_p + r12_p .* exp(2i*beta)) ./ (1 + r01_p.*r12_p .* exp(2i*beta));

    % --- 未偏振平均 ---
    R_1 = 0.5*(abs(r_s).^2 + abs(r_p).^2);
    R_1 = real(R_1(:));
end

function [r_s, r_p] = r_s_p(n1, n2, th1, th2)
    % 菲涅耳振幅反射系数（允许复数角与复折射率）
    r_s = (n1.*cos(th1) - n2.*cos(th2)) ./ (n1.*cos(th1) + n2.*cos(th2));
    r_p = (n2.*cos(th1) - n1.*cos(th2)) ./ (n2.*cos(th1) + n1.*cos(th2));
end

%% ==================== 工具：由 N, μ, m* 计算 Drude 参数 (cm^-1) ====================
function [nu_p, gam_p] = drude_from_N_mu(N_cm3, mu_cm2Vs, m_eff_rel)
    % N_cm3     : 载流子浓度 (cm^-3)
    % mu_cm2Vs  : 迁移率 (cm^2/V·s)
    % m_eff_rel : 有效质量相对 m0（如电子 0.26）
    %
    % 返回：
    % nu_p  : 等离子频率（单位 cm^-1）
    % gam_p : 阻尼（碰撞频率以波数表示，单位 cm^-1）
    %
    % 说明：以波数 ν 表示 Drude
    %   eps(ν) = eps_inf - ν_p^2 / (ν^2 + i γ_p ν)
    % 这里的 ν_p, γ_p 与输入 nu 单位一致（cm^-1）。

    % 物理常数
    e   = 1.602176634e-19;     % C
    eps0= 8.8541878128e-12;    % F/m
    c   = 2.99792458e10;       % cm/s  （注意：用 cm/s 以统一到 cm^-1）
    m0  = 9.1093837015e-31;    % kg

    % 单位换算
    N_m3  = N_cm3 * 1e6;                 % cm^-3 -> m^-3
    mu_m2 = mu_cm2Vs * 1e-4;             % cm^2/Vs -> m^2/Vs
    m_eff = m_eff_rel * m0;

    % 角频率形式
    omega_p = sqrt(N_m3*e^2/(eps0*m_eff));  % rad/s
    gamma   = e/(m_eff*mu_m2);              % rad/s  (γ = e / (m* μ))

    % 换算到波数（cm^-1）： ν = ω / (2π c) ；此处 c 用 cm/s
    nu_p  = omega_p / (2*pi*c);
    gam_p = gamma   / (2*pi*c);
end
