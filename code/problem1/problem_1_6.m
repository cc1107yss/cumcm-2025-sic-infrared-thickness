function ir_thickness_fj1()
% IR外延层厚度计算（反射率-波数，考虑 n(σ) 色散）—— 无工具箱版本
% 数据文件：fj1.xlsx  （第1列=波数 cm^-1，第3列=反射率 %）
% 可选折射率表：n_table.xlsx（第1列=波数 cm^-1，第2列=n）
%
% 运行：在同目录 MATLAB 命令行输入 ->  ir_thickness_fj1
% 结果：命令窗打印厚度统计，弹出两幅图
%
% ---------------------------------------------------------------
%% ===================== 用户参数 ================================
file_data   = 'fj_1.xlsx';    % 你的数据表
sheet_data  = 1;             % 工作表索引/名称
use_valleys = true;          % true=用“谷”做条纹（推荐），false=用“峰”
smooth_win  = 11;            % 移动平均窗口（奇数，>=3）
norm_baseline_win = 101;     % 基线（包络）移动平均窗口（奇数，> smooth_win）
min_prom_frac = 0.005;       % 极值相对prominence阈值(0~1)，越大越严格
min_dist_cm1  = 10;          % 极值间最小波数间距（防止密集误检），0=不限制

% 折射率：若存在 n_table.xlsx 则自动用表插值；否则使用 n_fun
file_n_tab  = 'n_table.xlsx';  % 若没有就让它找不到，自然走 n_fun
sheet_n     = 1;

% n_fun：当没有 n_table.xlsx 时启用。请按材料改写（示例为常数3.40）。
n_fun_fallback = @(s) 3.40 + 0.*s;

% 全局线性拟合的鲁棒设置
robust_iter = 3;             % 迭代剔除离群次数
sigma_clip  = 3.0;           % 残差的 σ 裁剪阈值

% 图形控制
do_plot = true;

%% ===================== 读取与预处理 ===========================
M = readmatrix(file_data,'Sheet',sheet_data);
assert(size(M,2) >= 3, 'fj1.xlsx 至少需要三列：第1列波数，第3列反射率(%%)。');

sigma = M(:,1);            % cm^-1
R_pct = M(:,3);            % %
sigma = sigma(:);
R = R_pct(:) / 100;        % 转换为 0~1

mask = isfinite(sigma) & isfinite(R);
sigma = sigma(mask); R = R(mask);
[sigma, ord] = sort(sigma,'ascend'); R = R(ord);

% 平滑（移动平均，无工具箱）
smooth_win = enforceOdd(smooth_win);
R_sm = movavg(R, smooth_win);

% 基线归一化：用更大的窗口做包络，再做 R_norm = R_sm ./ baseline
norm_baseline_win = max(norm_baseline_win, smooth_win*3);
norm_baseline_win = enforceOdd(norm_baseline_win);
R_base = movavg(R_sm, norm_baseline_win);
R_base = max(R_base, eps); % 避免除0
R_norm = R_sm ./ R_base;

%% ===================== 极值检测（无 findpeaks） ================
% 先找局部极值（通过符号变化），再计算简化 prominence 并筛选
[pk_idx_peak, pk_idx_valley] = localExtrema(R_norm);

if use_valleys
    idx = pk_idx_valley;
else
    idx = pk_idx_peak;
end

% 计算简化 prominence：与左右邻域局部极值的差（相对R范围）
prom = localProminence(R_norm, idx,  round(norm_baseline_win/4));
% 相对prominence（归一到0~1）
prom_rel = prom / max(prom + eps);

% 按 prominence 阈值筛选
keep = prom_rel >= min_prom_frac;
idx  = idx(keep);
prom_rel = prom_rel(keep);

% 最小波数间距筛选（防误检）
if min_dist_cm1 > 0 && numel(idx) > 1
    idx = enforceMinSpacing(sigma, idx, min_dist_cm1, R_norm, use_valleys);
    % 重新构建 prom（以免索引错位）
    prom = localProminence(R_norm, idx, round(norm_baseline_win/4));
    prom_rel = prom / max(prom + eps);
end

assert(numel(idx) >= 2, '检测到的条纹极值数量不足（<2）。请适当调低阈值或参数。');

sig_pk = sigma(idx);
R_pk   = R(idx);
[p_sig, ord2] = sort(sig_pk, 'ascend');
sig_pk = p_sig; R_pk = R_pk(ord2); prom_rel = prom_rel(ord2);

%% ===================== n(σ) 的获取：表插值或回退函数 ============
if exist(file_n_tab,'file') == 2
    N = readmatrix(file_n_tab,'Sheet',sheet_n);
    assert(size(N,2) >= 2, 'n_table.xlsx 应为两列：波数cm^-1、n');
    s_n = N(:,1); n_v = N(:,2);
    m = isfinite(s_n) & isfinite(n_v);
    s_n = s_n(m); n_v = n_v(m);
    [s_n, ii] = sort(s_n,'ascend'); n_v = n_v(ii);
    n_fun = @(s) interp1(s_n, n_v, s, 'linear', 'extrap');
else
    n_fun = n_fun_fallback;
end

%% ===================== 厚度估计 1：逐对色散法 ====================
s1 = sig_pk(1:end-1);
s2 = sig_pk(2:end);
n1 = n_fun(s1);
n2 = n_fun(s2);

den = 2*(n2.*s2 - n1.*s1);
ok  = isfinite(den) & den > 0;

d_pair_cm = nan(size(den));
d_pair_cm(ok) = 1 ./ den(ok);
d_pair_um = d_pair_cm * 1e4;
s_mid = 0.5*(s1+s2);

% 权重：用相邻两点 prominence 的几何平均
prom_pair = sqrt(prom_rel(1:end-1) .* prom_rel(2:end));
wgt = zeros(size(prom_pair));
wgt(ok) = prom_pair(ok);
if sum(wgt) > 0, wgt = wgt / sum(wgt); end

% 统计（不用工具箱）
d_mean_um   = mean(d_pair_um(ok));
d_wmean_um  = sum(d_pair_um(ok) .* wgt(ok));
d_median_um = median(d_pair_um(ok));
med0 = median(d_pair_um(ok));
mad_um = 1.4826 * median(abs(d_pair_um(ok) - med0));  % robust σ
sem_um = std(d_pair_um(ok)) / max(sqrt(nnz(ok)),1);

%% ===================== 厚度估计 2：全局线性拟合（推荐） ==========
% 关系：k = a * (n(σ)σ) + b，其中 a = 2d
x = n_fun(sig_pk) .* sig_pk;           % 自变量
k = (0:numel(sig_pk)-1)';              % 相邻级次（次序）编号
w = prom_rel;                          % 权重：prominence

[a, b, keep_mask] = robustWeightedLS(x, k, w, robust_iter, sigma_clip);
d_global_um = (a / 2) * 1e4;

%% ===================== 输出 ===========================
fprintf('\n===== 外延层厚度结果（考虑 n(σ)） =====\n');
fprintf('有效条纹对数：%d / %d\n', nnz(ok), numel(ok));
fprintf('逐对法：\n');
fprintf('  均值    d  = %.4f µm\n', d_mean_um);
fprintf('  加权均值 d  = %.4f µm\n', d_wmean_um);
fprintf('  中位数  d  = %.4f µm\n', d_median_um);
fprintf('  稳健散布(MAD->σ) ≈ %.4f µm\n', mad_um);
fprintf('  标准误差(均值)   ≈ %.4f µm\n', sem_um);
fprintf('全局线性拟合法（推荐）：\n');
fprintf('  d_global = %.4f µm  （已鲁棒剔除 %d 个离群）\n', d_global_um, numel(k)-nnz(keep_mask));

%% ===================== 绘图 ===========================
if do_plot
    figure('Name','Reflectance (raw/smoothed/normalized) & extrema','Color','w');
    subplot(3,1,1);
    plot(sigma, R, '-', 'LineWidth',1); grid on;
    xlabel('\sigma (cm^{-1})'); ylabel('R (raw)');
    title('Raw reflectance');

    subplot(3,1,2);
    plot(sigma, R_sm, '-', 'LineWidth',1); grid on;
    xlabel('\sigma (cm^{-1})'); ylabel('R (smoothed)');
    title(sprintf('Smoothed (movavg, win=%d)', smooth_win));

    subplot(3,1,3);
    plot(sigma, R_norm, '-', 'LineWidth',1); hold on;
    scatter(sig_pk, R_pk, 18, 'filled');
    grid on; xlabel('\sigma (cm^{-1})'); ylabel('R_{norm}');
    title('Baseline-normalized & detected extrema');
end

figure('Name','Thickness per adjacent pair & global fit','Color','w');
scatter(s_mid(ok), d_pair_um(ok), 24, 'filled'); grid on; hold on;
yline(d_wmean_um, '--', sprintf('pair weighted mean = %.4f \\mum', d_wmean_um));
yline(d_global_um, '-',  sprintf('global fit d = %.4f \\mum', d_global_um));
xlabel('Mid wavenumber \sigma_{mid} (cm^{-1})');
ylabel('Thickness (\mum)');
title('Per-pair thickness (dispersion-aware) & global-fit');

end % ======= 主函数结束 =======


%% ===================== 辅助函数 ================================
function y = movavg(x, win)
% 简单移动平均（边缘用镜像填充），无工具箱
win = max(3, enforceOdd(win));
half = (win-1)/2;
x = x(:);
% 镜像扩展
xl = flipud(x(1:half));
xr = flipud(x(end-half+1:end));
xe = [xl; x; xr];
k = ones(win,1)/win;
y = conv(xe, k, 'same');
y = y(half+1:end-half);
end

function w = enforceOdd(w)
if mod(w,2)==0, w = w+1; end
end

function [idx_peak, idx_valley] = localExtrema(y)
% 基于一阶差分符号变化找极值（无工具箱）
y = y(:);
dy = diff(y);
sg = sign(dy);
dsg = diff(sg);
% 峰：导数由正变负（+ -> -） => dsg = -2
% 谷：导数由负变正（- -> +） => dsg = +2
idx_peak   = find(dsg < 0) + 1;
idx_valley = find(dsg > 0) + 1;

% 去除边界与NaN
idx_peak   = idx_peak(isfinite(y(idx_peak)));
idx_valley = idx_valley(isfinite(y(idx_valley)));
end

function prom = localProminence(y, idx, rad)
% 简化 prominence：峰值与左右邻域最小/最大值之差
% rad 为左右搜索半径（索引）
y = y(:); n = numel(y);
rad = max(3, rad);
prom = zeros(size(idx));
for k = 1:numel(idx)
    i = idx(k);
    L = max(1, i-rad);
    R = min(n, i+rad);
    yseg = y(L:R);
    yi   = y(i);
    % 峰与“局部两侧最小值”的差；谷与“局部两侧最大值”的差（取正）
    left_min  = min(y(L:i));
    right_min = min(y(i:R));
    left_max  = max(y(L:i));
    right_max = max(y(i:R));
    prom(k) = max([ yi - min(left_min,right_min), ...
                    max(left_max,right_max) - yi,  eps ]);
end
end

function idx_kept = enforceMinSpacing(x, idx, minDist, y, use_valleys)
% 保证极值点在自变量x上至少相隔 minDist（cm^-1）
% 采用贪心：按prominence大到小保留
prom = localProminence(y, idx, max(3, round(numel(y)/100)));
% 排序
[~, order] = sort(prom, 'descend');
keep = false(size(idx));
for k = 1:numel(order)
    i = order(k);
    if ~keep(i)
        xi = x(idx(i));
        % 若与已保留点过近则丢弃
        tooClose = false;
        for j = find(keep).'
            xj = x(idx(j));
            if abs(xi - xj) < minDist
                tooClose = true; break;
            end
        end
        if ~tooClose
            keep(i) = true;
        end
    end
end
idx_kept = sort(idx(keep));
end

function [a, b, keep_mask] = robustWeightedLS(x, k, w, niter, sigclip)
% 加权线性回归 + 迭代3σ剔除离群（无工具箱）
x = x(:); k = k(:); w = w(:);
w = w / max(w + eps);
A = [x, ones(size(x))];
keep_mask = true(size(x));

for it = 1:max(1,niter)
    % 仅用保留样本
    A1 = A(keep_mask,:); k1 = k(keep_mask); w1 = w(keep_mask);
    W = diag(w1 + eps);
    theta = (A1.'*W*A1)\(A1.'*W*k1);
    k_fit = A1*theta;
    r = k1 - k_fit;
    % 用 MAD 估计 σ
    s = 1.4826 * median(abs(r - median(r)));
    if s <= 0, s = std(r); end
    if s <= 0, break; end
    new_keep = abs(k - (A*theta)) <= sigclip * s;
    % 若没有变化则停止
    if all(new_keep == keep_mask), keep_mask = new_keep; break; end
    keep_mask = new_keep;
end

% 最终解
A1 = A(keep_mask,:); k1 = k(keep_mask); w1 = w(keep_mask);
W = diag(w1 + eps);
theta = (A1.'*W*A1)\(A1.'*W*k1);
a = theta(1); b = theta(2);
end
