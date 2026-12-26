g_val = 9.8;        % 重力加速度 (m/s^2)
Ts_val = 0.001;        % 控制周期 (s)

%% 几何参数 (m)
R_w_val = 0.058;        % 驱动轮半径
R_l_val = 0.4386/2;       % 驱动轮半轮距
z_c_val = 0.0065;     % 机体质心到左右腿连线中心的垂直距离偏移  % 需根据载弹量调整
x_c_val = -0.02575;        % 机体质心到左右腿连线中心的水平距离偏移 % 需根据载弹量调整
l_c_val = sqrt(x_c_val^2 + z_c_val^2); % 机体质心到左右腿连线中心的距离
phi_c_val = atan2(x_c_val, z_c_val); % 机体质心位置与水平线的夹角 (修改修复了x和z相反的问题)
l_l_val = 0.18;        % 左腿长度
l_r_val = 0.18;        % 右腿长度
lw_dis = 0.04972;
lk_dis = 0.13028;
l_h = 0.105342;
l_w_l_val = sqrt(l_h^2 + lw_dis^2);     % 左轮轴到左腿质心的距离
l_w_r_val = sqrt(l_h^2 + lw_dis^2);     % 右轮轴到右腿质心的距离
l_b_l_val = sqrt(l_h^2 + lk_dis^2);     % 左腿髋关节到左腿质心的距离
l_b_r_val = sqrt(l_h^2 + lk_dis^2);     % 右腿髋关节到右腿质心的距离

%% 质量参数 (kg)
m_w_val = 0.365;        % 单个驱动轮(转子)质量
m_l_l_val = 1.07;        % 单条腿部(连杆)质量
m_l_r_val = 1.07;        % 单条腿部(连杆)质量
m_b_val = 21;       % 机体质量  % 需根据载弹量调整

%% 转动惯量 (kg*m^2)
I_w_val = 0.000482219;   % 驱动轮转动惯量 
I_b_val = 0.420292;  % 机体 Pitch 轴转动惯量  % 需根据载弹量调整

I_zz_val = 0.569786;  % 整机 Yaw 轴转动惯量  % 需根据载弹量调整
I_l_l_val = 0.009825;        % 左腿转动惯量 (对质心)
I_l_r_val = 0.009825;        % 右腿转动惯量 (对质心)

%% 拟合参数 (基于实验数据拟合得到的线性模型参数)
% 自变量：腿长 l (髋关节到轮轴距离, 单位: m)
l_1D_vec = [0.14,0.16,0.18,0.20,0.22,0.24,0.26,0.29,0.32];

% 因变量 1：l_w_y (轮轴中心到腿部质心沿腿轴线的投影距离, 单位: m)
lw_y_1D_vec = [0.116,0.122,0.130,0.138,0.147,0.156,0.165,0.180,0.194];

% 因变量 2：l_b_y (髋关节中心到腿部质心沿腿轴线的投影距离, 单位: m)
% 注：理论上应满足 lw_y + lb_y = l。如果测量数据有偏差，这里也会进行拟合。
lb_y_1D_vec = [0.023,0.037,0.049,0.061,0.072,0.083,0.094,0.109,0.125];

% 因变量 3：delta (腿部质心偏离腿轴线的垂直距离, 单位: m)
% 向前偏置为正。对于非对称腿部结构，此项随腿长变化可能非线性。
delta_1D_vec = [-0.107,-0.106,-0.105,-0.103,-0.101,-0.099,-0.095,-0.090,-0.084];

% 因变量 4：I_leg (腿部组件绕自身质心的转动惯量, 单位: kg*m^2)
% 注意：仅包含腿部零件，不包含轮子转子。
Ileg_1D_vec = [0.00778,0.00966,0.009825,0.00999,0.01017,0.01036,0.01057,0.01089,0.01125];

% 计算腿部质心位置与腿轴线的距离（即腿部质心相对于腿轴线的实际位置），以及腿部质心相对于髋关节的实际位置。
lb_1D_vec = zeros(size(l_1D_vec));
lw_1D_vec = zeros(size(l_1D_vec));
for i = 1:length(l_1D_vec)
    lw_1D_vec(i) = sqrt(lw_y_1D_vec(i)^2 + delta_1D_vec(i)^2);
    lb_1D_vec(i) = sqrt(lb_y_1D_vec(i)^2 + delta_1D_vec(i)^2);
end

%% lqr参数 （需要根据实际情况调整）
cost_x=[600 1000 5000 80 15 2 15 2 90000 500];
cost_u=[50 50 1 1];

Q = diag(cost_x);
R = diag(cost_u);

%% 保存静态参数到 MAT 文件（上一级 data 目录）
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir)
    script_dir = pwd;
end
project_dir = fileparts(script_dir);
data_dir = fullfile(project_dir, 'data');
if ~exist(data_dir, 'dir')
    mkdir(data_dir);
end

static_param_file = fullfile(data_dir, 'static_params.mat');
param_vars = who('*_val', '*_1D_vec', 'cost_x', 'cost_u', 'Q', 'R');
save(static_param_file, param_vars{:});
fprintf('静态参数已保存到: %s\n', static_param_file);