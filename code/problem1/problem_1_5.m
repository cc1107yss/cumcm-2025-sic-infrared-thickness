%% plot_MDF_Film_10deg.m
% 用文献参数绘制 SiC 外延层红外反射率曲线（空气/外延层/衬底，含干涉）
% 入射角：10°
% 不做数据拟合，只输出理论曲线

clear; clc;

%% -------------------- 1) 频率范围 --------------------
nu = linspace(399.6747, 4000.122, 20000).';   % 波数范围 (cm^-1)
%% -------------------- 2) 文献参数（Oishi 2006, JJAP 45 L1226） --------------------
% 外延层与衬底都使用相同的声子参数，不同点在自由载流子
eps_inf = 6.56;        % 高频介电常数
nu_TO   = 798;         % TO 声子频率 (cm^-1)
nu_LO   = 970;         % LO 声子频率 (cm^-1)
gam_TO  = 5;           % TO 阻尼 (cm^-1)
gam_LO  = 5;           % LO 阻尼 (cm^-1)

% 自由载流子等离子体频率 (初始文献值，可根据掺杂不同设置)
nu_p_epi = 50;         % 外延层
gam_p_epi = 30;
nu_p_sub = 0;          % 衬底本征近似
gam_p_sub = 0;

% 外延层厚度
d_um = 6.6;            % μm

theta_i_deg = 10;      % 入射角 10°

%% -------------------- 3) 计算反射率 --------------------
R_theory = reflectivity_MDF_film(nu, eps_inf, nu_TO, nu_LO, gam_TO, gam_LO, ...
    nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, d_um, theta_i_deg);

%% -------------------- 4) 绘图 --------------------
figure('Color','w');
plot(nu, R_theory, 'r-', 'LineWidth', 1.8);
xlabel('波数 \nu (cm^{-1})'); ylabel('反射率 R');
title(sprintf('SiC 外延层反射率谱 (空气/外延层/衬底, \\theta_i = %d^\\circ)', theta_i_deg));
grid on; box on;

%% ==================== 子函数：薄膜干涉 + MDF 介电函数 ====================
function R = reflectivity_MDF_film(nu, eps_inf, nu_TO, nu_LO, gam_TO, gam_LO, ...
    nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, d_um, theta_i_deg)

    nu = nu(:);                      % 列向量
    d_cm = d_um * 1e-4;              % μm -> cm
    n0 = 1.0;                        % 空气

    % --- 介电函数 ---
    % 外延层
    eps_epi = eps_inf .* ((nu_LO^2 - nu.^2 - 1i*gam_LO.*nu) ./ ...
                          (nu_TO^2 - nu.^2 - 1i*gam_TO.*nu)) ...
              - (nu_p_epi.^2) ./ (nu.^2 + 1i*gam_p_epi.*nu);
    % 衬底
    eps_sub = eps_inf .* ((nu_LO^2 - nu.^2 - 1i*gam_LO.*nu) ./ ...
                          (nu_TO^2 - nu.^2 - 1i*gam_TO.*nu)) ...
              - (nu_p_sub.^2) ./ (nu.^2 + 1i*gam_p_sub.*nu);

    n1 = sqrt(eps_epi);              % 外延层复折射率
    n2 = sqrt(eps_sub);              % 衬底复折射率

    % --- 斜入射：各层折射角 ---
    theta_i = deg2rad(theta_i_deg);
    theta1 = asin((n0./n1) .* sin(theta_i));
    theta2 = asin((n0./n2) .* sin(theta_i));

    % --- 界面菲涅耳反射系数 ---
    [r01_s, r01_p] = r_s_p(n0, n1, theta_i, theta1);
    [r12_s, r12_p] = r_s_p(n1, n2, theta1, theta2);

    % --- 薄膜相位厚度 ---
    beta = 2*pi .* nu .* n1 .* cos(theta1) .* d_cm;

    % --- 干涉公式 ---
    r_s = (r01_s + r12_s .* exp(2i*beta)) ./ (1 + r01_s.*r12_s .* exp(2i*beta));
    r_p = (r01_p + r12_p .* exp(2i*beta)) ./ (1 + r01_p.*r12_p .* exp(2i*beta));

    % 未偏振平均
    R = 0.5*(abs(r_s).^2 + abs(r_p).^2);
    R = real(R(:));
end

function [r_s, r_p] = r_s_p(n1, n2, th1, th2)
    r_s = (n1.*cos(th1) - n2.*cos(th2)) ./ (n1.*cos(th1) + n2.*cos(th2));
    r_p = (n2.*cos(th1) - n1.*cos(th2)) ./ (n2.*cos(th1) + n1.*cos(th2));
end


nu0 = 399.6747;   % cm^-1
theta_i_deg = 10;

% 计算介电常数
eps_epi = eps_inf .* ((nu_LO^2 - nu0.^2 - 1i*gam_LO.*nu0) ./ ...
                      (nu_TO^2 - nu0.^2 - 1i*gam_TO.*nu0)) ...
          - (nu_p_epi.^2) ./ (nu0.^2 + 1i*gam_p_epi.*nu0);

eps_sub = eps_inf .* ((nu_LO^2 - nu0.^2 - 1i*gam_LO.*nu0) ./ ...
                          (nu_TO^2 - nu0.^2 - 1i*gam_TO.*nu0)) ...
              - (nu_p_sub.^2) ./ (nu0.^2 + 1i*gam_p_sub.*nu0);

    n1 = sqrt(eps_epi);              % 外延层复折射率
    n2 = sqrt(eps_sub);              % 衬底复折射率

theta_i = deg2rad(theta_i_deg);
theta1 = asin((1./n1).*sin(theta_i));
costh1 = cos(theta1);

fprintf('n1 = %.6f %+.6fi\n', real(n1), imag(n1));
fprintf('n2 = %.6f %+.6fi\n', real(n2), imag(n2));
fprintf('cos(theta1) = %.6f %+.6fi\n', real(costh1), imag(costh1));

d_1= 1e4 / (4*n1.*cos(theta1)*nu0);
n_2=sqrt(n2);
d_2= 1e4 / (4*n_2.*cos(theta1)*nu0);
fprintf('d_1 = %.6f %+.6fi\n', real(d_1), imag(d_1));
fprintf('d_2 = %.6f %+.6fi\n', real(d_2), imag(d_2));
R_1 = reflectivity_MDF_film(nu0, eps_inf, nu_TO, nu_LO, gam_TO, gam_LO, ...
    nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, d_1, theta_i_deg);
R_2 = reflectivity_MDF_film(nu0, eps_inf, nu_TO, nu_LO, gam_TO, gam_LO, ...
    nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, d_2, theta_i_deg);
fprintf('R_1 = %.6f %+.6fi\n', real(R_1), imag(R_1));
fprintf('R_2 = %.6f %+.6fi\n', real(R_2), imag(R_2));