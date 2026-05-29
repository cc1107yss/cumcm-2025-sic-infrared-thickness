%% 1) 读数据
xlsName = 'fj_3.xlsx';
T = readtable(xlsName);
nu_exp = T{:,1};           % 波数 cm^-1
R_exp  = T{:,end}/100;     % 反射率 [0,1]
[nu_exp, idx] = sort(nu_exp(:),'ascend'); R_exp = R_exp(idx);

%% 2) 参数 (Si: Drude+Lorentz) + 去相干/角度/分辨率
% p = [eps_inf, nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, ...
%      S1, nu0_1, gam_1, d_um, sigma_d_um, dtheta_deg, dnu_fwhm]
p0 = [11.7, ...
       80,   40, ...     % epi:  ~1e16 cm^-3, μ~1200 -> νp~60–90, γ~25–35；给稍大些以适应样片差异
     1200,  250, ...     % sub:  1e18–1e19 cm^-3, μ~100–300 -> νp~800–2000, γ~120–360
       1.5, 9000, 9000, ... % 弱Lorentz（高于测量上限，充当缓慢色散；也可将 S1=0）
      110.0, 0.20, 0.40, 4.0]; % 厚度估 11 μm；厚度起伏 0.2 μm；角宽 0.4°；FTIR分辨率约 1 cm^-1

% —— 边界 ——（收紧到合理物理范围，能显著稳住收敛）
lb = [11.0,   10,  10,   400,   80,   0, 6000, 3000,   9.0, 0.00, 0.00,  2.0];
ub = [120.8,  300, 120,  2500,  600,   5,12000,15000,  15.0, 0.60, 1.00, 20.0];

theta_i_deg = 10;
film_fun = @(p,nu) R_model_Si(nu,p,theta_i_deg);

%% 3) 拟合
opts = optimoptions('lsqcurvefit','Algorithm','trust-region-reflective', ...
    'Display','iter-detailed','FiniteDifferenceType','central', ...
    'StepTolerance',1e-12,'FunctionTolerance',1e-12,'OptimalityTolerance',1e-10, ...
    'MaxFunctionEvaluations',2e2,'MaxIterations',2e3);

[p_fit, R_model_at_exp] = lsqcurvefit(film_fun,p0,nu_exp,R_exp,lb,ub,opts);

% 平滑曲线（细网格）
nu_fine = linspace(min(nu_exp),max(nu_exp),7400).';
R_fit_fine = film_fun(p_fit,nu_fine);

% 拟合优度
[SSE,RMSE,MAE,R2,R2adj] = goodness_of_fit(R_model_at_exp,R_exp,numel(p_fit));
fprintf('\n---- 拟合结束 ----\n'); disp(array2table(p_fit(:).','VariableNames', ...
    {'eps_inf','nu_p_epi','gam_p_epi','nu_p_sub','gam_p_sub','S1','nu0_1','gam_1','d_um','sigma_d_um','dtheta_deg','dnu_fwhm'}));
fprintf('SSE=%g  RMSE=%g  MAE=%g  R2=%.6f  R2adj=%.6f\n',SSE,RMSE,MAE,R2,R2adj);

% 作图
figure('Color','w'); 
plot(nu_exp,R_exp,'b.','LineWidth',0.1)
xlabel('波数 \nu (cm^{-1})'); ylabel('反射率 R');
legend('实验数据','改进模型','Location','best')
title(sprintf('空气/Si外延/Si衬底 反射率（\\theta_i\\approx %g^\\circ, 含去相干/角平均/分辨率）',theta_i_deg))
grid on; box on

figure('Color','w'); 
plot(nu_fine,R_fit_fine,'r-','LineWidth',1.6)
xlabel('波数 \nu (cm^{-1})'); ylabel('反射率 R');
legend('模型拟合','改进模型','Location','best')
title(sprintf('空气/Si外延/Si衬底 反射率（\\theta_i\\approx %g^\\circ, 含去相干/角平均/分辨率）',theta_i_deg))
grid on; box on
%% -------- 子函数们 --------
function R = R_model_Si(nu, p, theta_i_deg)
    % 解析参数
    eps_inf   = p(1);
    nu_p_epi  = p(2);  gam_p_epi = p(3);
    nu_p_sub  = p(4);  gam_p_sub = p(5);
    S1        = p(6);  nu0_1 = p(7);  gam_1 = p(8);
    d_um      = p(9);
    sigma_um  = p(10);          % 厚度起伏(μm)
    dtheta    = deg2rad(p(11)); % 角度半宽(弧度)
    dnu_fwhm  = p(12);          % 分辨率(cm^-1), 高斯FWHM

    % 角度高斯权重
    theta0 = deg2rad(theta_i_deg);
    nAng = 7;                           % 角度采样点（奇数）
    xi = linspace(-1,1,nAng);           % 归一坐标
    thetas = theta0 + xi * dtheta;      % 线性近似; dtheta可很小
    w = exp(-0.5*(xi/0.6).^2); w = w/sum(w);   % 高斯权重（经验0.6可改）

    % 逐角度计算并加权
    R_stack = zeros(size(nu(:)));
    for k = 1:nAng
        R_stack = R_stack + w(k)*R_one_angle(nu, eps_inf, nu_p_epi, gam_p_epi, ...
                      nu_p_sub, gam_p_sub, S1, nu0_1, gam_1, d_um, sigma_um, thetas(k));
    end

    % 仪器分辨率卷积（高斯）
    if dnu_fwhm > 0
        R = gaussian_conv(nu, R_stack, dnu_fwhm);
    else
        R = R_stack;
    end
    R = real(R(:));
end

function R = R_one_angle(nu, eps_inf, nu_p_epi, gam_p_epi, nu_p_sub, gam_p_sub, S1, nu0_1, gam_1, d_um, sigma_um, theta_i)
    nu = nu(:);
    d_cm = d_um*1e-4; sigma_cm = sigma_um*1e-4; n0 = 1;

    % --- 介电函数（Si: Drude + 1xLorentz）---
    lor = S1.*(nu0_1.^2)./(nu0_1.^2 - nu.^2 - 1i*gam_1.*nu);
    eps_epi = eps_inf - (nu_p_epi.^2)./(nu.^2 + 1i*gam_p_epi.*nu) + lor;
    eps_sub = eps_inf - (nu_p_sub.^2)./(nu.^2 + 1i*gam_p_sub.*nu) + lor;

    n1 = sqrt(eps_epi); n2 = 0.9*sqrt(eps_sub);

    theta1 = asin((n0./n1).*sin(theta_i));  % 允许复角
    theta2 = asin((n0./n2).*sin(theta_i));

    [r01_s, r01_p] = r_s_p(n0,n1,theta_i,theta1);
    [r12_s, r12_p] = r_s_p(n1,n2,theta1,theta2);

    beta = 0.6*pi.*nu.*n1.*cos(theta1).*d_cm;       % 相位
    % 厚度起伏 -> 相干度因子 mu(nu)
    n1r = real(n1); mu = 0.9*exp(-2*(2*pi.*nu.*n1r.*cos(theta1).*sigma_cm).^2);

    exp2ib = mu .* exp(1.5i*beta);                  % 用 mu 缩放干涉项
    r_s = (r01_s + r12_s.*exp2ib) ./ (1 + r01_s.*r12_s.*exp2ib);
    r_p = (r01_p + r12_p.*exp2ib) ./ (1 + r01_p.*r12_p.*exp2ib);

    R = 0.5*(abs(r_s).^2 + abs(r_p).^2);
end

function [r_s, r_p] = r_s_p(n1, n2, th1, th2)
    r_s = (n1.*cos(th1) - n2.*cos(th2)) ./ (n1.*cos(th1) + n2.*cos(th2));
    r_p = (n2.*cos(th1) - n1.*cos(th2)) ./ (n2.*cos(th1) + n1.*cos(th2));
end

function Rconv = gaussian_conv(nu, R, fwhm)
    if fwhm<=0, Rconv = R; return; end
    nu = nu(:); R = R(:);
    dnu = median(diff(nu));                      % 近似均匀采样
    sigma = fwhm / (2*sqrt(2*log(2)));
    W = ceil(6*sigma/dnu);
    grid = (-W:W)'*dnu;
    g = exp(-0.5*(grid/sigma).^2); g = g/sum(g);
    Rpad = padarray(R,[W 0],'replicate','both');
    Rconv = conv(Rpad,g,'same'); Rconv = Rconv(W+1:end-W);
end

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
    R2adj = 1 - ( (SSE/max(1,n - pcount)) / max(eps,(SST/max(1,n - 1))) );
end
