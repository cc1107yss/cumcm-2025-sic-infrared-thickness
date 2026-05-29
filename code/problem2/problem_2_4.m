data = xlsread('data2.xlsx');

% 去除NaN（如果有空值）
data = data(~isnan(data));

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