%% =========================================
%  峰/谷检测（仅使用：波数阈值 = 50 cm^-1）
%  - 数据：fj_1.xlsx
%  - 自变量：波数 (cm^-1) = 第一列
%  - 因变量：反射率 (%)   = 第三列
%  - 功能：平滑 + 自适应显著性 + cm^-1 间距阈值
% ==========================================

clear; clc; close all;

%% ===== 用户物理参数（新增） =====
theta_i_deg = 10;     % 入射角(度) —— 按需修改
n1 = 1.0;             % 入射介质折射率（空气=1）

% ===== MDF 参数（示例；请用你的材料拟合值替换） =====
mdfParams.eps_inf = 1.0;
mdfParams.drude   = struct('wp', 0.0, 'gamma', 0.0); % 若绝缘体/半导体可设 0
mdfParams.lorentz = [ ...
    struct('Aj', 2.0, 'Ej', 3.0, 'Gamma', 0.2)      % 可添加多个振子
];

%% 读取数据
data = readtable('fj_2.xlsx');
x = data{:,1};   % 波数 (cm^-1)
y = data{:,2};   % 反射率 (%)

%% 预处理
valid_idx = ~isnan(x) & ~isnan(y);
x = x(valid_idx);
y = y(valid_idx);

smooth_method = 'movmedian';
smooth_window = 11;        % 建议奇数
y_smooth = smoothdata(y, smooth_method, smooth_window);

%% 自适应显著性阈值（基于一阶差分的 MAD）
dy = diff(y_smooth);
mad_val   = median(abs(dy - median(dy)));
sigma_est = 1.4826 * mad_val;
prom_mult = 20;
min_prom  = max(eps, prom_mult * sigma_est);
min_height = [];

%% 仅设置“波数阈值 = 50 cm^-1”（最小峰间距）  %%%%%% <-- 修正为 50
desired_spacing_cm1   = 50;                              % 原脚本里写 50 实际赋值 15，这里修正
dx                    = median(diff(x));
min_peak_distance_pts = max(1, round(desired_spacing_cm1 / dx));

%% 组装 findpeaks 参数
function_args = {'MinPeakProminence', min_prom, ...
                 'MinPeakDistance',   min_peak_distance_pts};
if ~isempty(min_height)
    function_args = [function_args, {'MinPeakHeight', min_height}];
end

%% 查找波峰与波谷（一次全域检测）
[pk_val,      pk_loc_all,  pk_w_all,  pk_prom_all]  = findpeaks(y_smooth,  function_args{:});
[val_val_neg, val_loc_all, val_w_all, val_prom_all] = findpeaks(-y_smooth, function_args{:});
val_val = -val_val_neg;

%% 可视化
figure('Name','Peaks & Valleys (Spacing = 50 cm^{-1})');
plot(x, y, 'Color',[0.75 0.75 0.75], 'DisplayName','原始'); hold on;
plot(x, y_smooth, 'b-', 'LineWidth',1.2, 'DisplayName','平滑');
plot(x(pk_loc_all),  pk_val,  'rv', 'MarkerFaceColor','r', 'DisplayName','波峰');
plot(x(val_loc_all), val_val, 'bv', 'MarkerFaceColor','b', 'DisplayName','波谷');
legend('Location','best'); grid on;
xlabel('波数 (cm^{-1})');
ylabel('反射率 (%)');
ttl = sprintf('MinProm=%.3g | MinDist=%d点(≈%.2f cm^{-1})', ...
    min_prom, min_peak_distance_pts, min_peak_distance_pts*dx);
title(ttl);

%% 结果表格（全部）
peaks_tbl = table( ...
    x(pk_loc_all),  pk_val,  pk_prom_all, pk_w_all, ...
    'VariableNames', {'Wavenumber_cm_1','Reflectance_percent','Prominence','Width_points'});

valleys_tbl = table( ...
    x(val_loc_all), val_val, val_prom_all, val_w_all, ...
    'VariableNames', {'Wavenumber_cm_1','Reflectance_percent','Prominence','Width_points'});

disp('—— 波峰（全部） ——');   disp(peaks_tbl);
disp('—— 波谷（全部） ——');   disp(valleys_tbl);

%% 仅位置（波数）列表（全部）
peak_wavenumbers   = x(pk_loc_all);
valley_wavenumbers = x(val_loc_all);

disp('—— 波峰对应的波数（全部） ——');
disp(peak_wavenumbers);
disp('—— 波谷对应的波数（全部） ——');
disp(valley_wavenumbers);

%% ===== 新增：相邻“波峰—波谷”配对 + MDF 计算 ΔP =====
% 合并极值点（1=峰, -1=谷），按位置排序后取相邻且一峰一谷
all_idx = [pk_loc_all; val_loc_all];
all_typ = [ones(size(pk_loc_all)); -ones(size(val_loc_all))];
[all_idx_s, ord2] = sort(all_idx, 'ascend');
all_typ_s = all_typ(ord2);

pairs = []; % 每行 [idx_peak, idx_valley]
for i = 1:numel(all_idx_s)-1
    if all_typ_s(i) ~= all_typ_s(i+1)
        if all_typ_s(i) == 1
            pairs(end+1,:) = [all_idx_s(i), all_idx_s(i+1)]; %#ok<AGROW>
        else
            pairs(end+1,:) = [all_idx_s(i+1), all_idx_s(i)]; %#ok<AGROW>
        end
    end
end
pairs = unique(pairs, 'rows', 'stable');

if isempty(pairs)
    warning('未形成有效的相邻“峰—谷”配对，ΔP 无法计算。');
else
    % ---- 物理量：从波数(cm^-1) -> k0(rad/m)、能量(eV) ----
    % k0 = 2π/λ = 2π * (100 * x)   (x单位 cm^-1)
    k0 = 2*pi * (100 .* x(:));                 % rad/m
    % E(eV) = (hc in eV·cm) * (x in cm^-1)
    hc_eV_cm = 1.239841984e-4;                 % eV·cm
    E_eV = hc_eV_cm .* x(:);                   % eV

    % MDF: ε(E) -> n = sqrt(ε)
    eps_MDF = mdf_epsilon_MDF(E_eV, mdfParams);
    n_mat   = sqrt(eps_MDF);                   % 复数
    % 斯涅尔：cosθt = sqrt(1 - (n1/n)^2 sin^2θi)
    theta_i = deg2rad(theta_i_deg);
    ratio   = (n1 ./ n_mat) .* sin(theta_i);
    cost    = sqrt(1 - ratio.^2);

    % 工程常用：取实部进入乘积（如需改为幅值可用 abs()）
    n_use   = real(n_mat);
    cost_use= real(cost);

    P = k0 .* n_use .* cost_use;               % P = k0 * n * cosθt

    % 按配对计算 ΔP
    Npair = size(pairs,1);
    dP    = zeros(Npair,1);
    out_rows = cell(Npair,1);
    for ii = 1:Npair
        ip = pairs(ii,1); it = pairs(ii,2);
        dP(ii) = P(ip) - P(it);
        out_rows{ii,1} = [ ...
            x(ip), x(it), ...                  % 峰/谷 波数
            k0(ip), k0(it), ...                % 峰/谷 k0
            n_use(ip), n_use(it), ...          % 峰/谷 n
            cost_use(ip), cost_use(it), ...    % 峰/谷 cosθt
            P(ip), P(it), ...                  % 峰/谷 P
            dP(ii) ...
        ];
    end
    out_mat = vertcat(out_rows{:});

    deltaP_tbl = array2table(out_mat, 'VariableNames', { ...
        'Peak_cm_1','Valley_cm_1', ...
        'k0_peak_rad_m','k0_valley_rad_m', ...
        'n_peak','n_valley', ...
        'cos_t_peak','cos_t_valley', ...
        'P_peak','P_valley', ...
        'DeltaP'});

    disp('—— 相邻“波峰—波谷” ΔP 结果 ——');
    disp(deltaP_tbl);

    % 如需导出，取消注释
    % writetable(deltaP_tbl,'peak_valley_DeltaP_MDF.csv');
end

%% ===== MDF 介电函数 =====
function eps = mdf_epsilon_MDF(E_eV, p)
% ε(E) = ε∞  - (wp^2)/(E^2 + i*gamma*E) 
E = E_eV(:).';
eps = p.eps_inf * ones(size(E));

if isfield(p,'drude') && ~isempty(p.drude) && (p.drude.wp>0)
    wp    = p.drude.wp;     % 等离子体能量 (eV)
    gamma = p.drude.gamma;  % 阻尼 (eV)
    eps = eps - (wp.^2) ./ (E.^2 + 1i*gamma.*E);
end

if isfield(p,'lorentz') && ~isempty(p.lorentz)
    for j = 1:numel(p.lorentz)
        Aj    = p.lorentz(j).Aj;
        Ej    = p.lorentz(j).Ej;
        Gamma = p.lorentz(j).Gamma;
        eps = eps + (Aj*Ej.^2) ./ (Ej.^2 - E.^2 - 1i*Gamma.*E);
    end
end

eps = eps.';  % 列向量
end

% 去除NaN（如果有空值）
data = abs(dP);

% 第一步：计算原始数据的均值和标准差
mu = mean(data);
sigma = std(data);

% 第二步：应用3σ原则，筛选正常数据
mask = (data >= mu - 3*sigma) & (data <= mu + 3*sigma);
data_filtered = data(mask);

% 第三步：对筛选后的数据重新计算均值和方差
final_mean = mean(data_filtered);
d=1e-4/2*final_mean;
% 输出结果
fprintf('剔除异常点后的均值为: %.4f\n', final_mean);
fprintf('d: %.4f\n',d);

