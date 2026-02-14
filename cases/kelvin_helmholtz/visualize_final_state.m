%% 可视化 KH 不稳定性最终流场状态
% 从重启文件加载数据并生成可视化

clear; clc;

% 添加工具函数路径
addpath('../../utils');

% 加载重启文件
restart_file = 'restart_kh.mat';
if ~exist(restart_file, 'file')
    error('重启文件不存在: %s', restart_file);
end

fprintf('加载重启文件: %s\n', restart_file);
data = load(restart_file);
state = data.state;

% 提取变量
pos = state.pos;
vel = state.vel;
rho = state.rho;
p = state.p;
colour = state.colour;
t = state.t;
step = state.step;

% 硬编码参数（从config_kh.ini）
Lx = 1.0;
Ly = 1.0;
h = 0.01;
U_bulk = 0.5;

n_total = size(pos, 1);

fprintf('时间: t=%.4f, 步数: %d, 粒子数: %d\n', t, step, n_total);

% 计算速度幅值
vmag = sqrt(vel(:, 1).^2 + vel(:, 2).^2);

% 创建可视化
fprintf('生成可视化...\n');
fig = figure('Color', 'w', 'Position', [120, 120, 1800, 600]);

% 子图1: x方向速度
subplot(1, 4, 1);
scatter(pos(:, 1), pos(:, 2), 9, vel(:, 1), 'filled');
axis equal;
xlim([0, Lx]);
ylim([0, Ly]);
grid on;
xlabel('x');
ylabel('y');
title(sprintf('u_x Velocity Field (t=%.3f)', t));
colormap(turbo);
colorbar;
caxis([-1, 1]);

% 子图2: y方向速度
subplot(1, 4, 2);
scatter(pos(:, 1), pos(:, 2), 9, vel(:, 2), 'filled');
axis equal;
xlim([0, Lx]);
ylim([0, Ly]);
grid on;
xlabel('x');
ylabel('y');
title(sprintf('u_y Velocity Field (t=%.3f)', t));
colormap(turbo);
colorbar;
caxis([-0.5, 0.5]);

% 子图3: 被动标量
subplot(1, 4, 3);
scatter(pos(:, 1), pos(:, 2), 9, colour, 'filled');
axis equal;
xlim([0, Lx]);
ylim([0, Ly]);
grid on;
xlabel('x');
ylabel('y');
title(sprintf('Colour (Passive Scalar) (t=%.3f)', t));
colormap(turbo);
colorbar;

% 子图4: 速度幅值
subplot(1, 4, 4);
scatter(pos(:, 1), pos(:, 2), 9, vmag, 'filled');
axis equal;
xlim([0, Lx]);
ylim([0, Ly]);
grid on;
xlabel('x');
ylabel('y');
title(sprintf('Velocity Magnitude (t=%.3f)', t));
colormap(turbo);
colorbar;

% 保存图像
result_png = sprintf('kh_final_state_t%.3f.png', t);
saveas(fig, result_png);
fprintf('结果图已保存: %s\n', result_png);

% 输出统计信息
fprintf('\n=== 流场统计 ===\n');
fprintf('外层速度: u_upper=%.4f, u_lower=%.4f\n', ...
    mean(vel(pos(:,2) > 0.9, 1)), mean(vel(pos(:,2) < 0.1, 1)));
fprintf('内层速度: u_center=%.4f\n', mean(vel(abs(pos(:,2) - 0.5) < 0.05, 1)));
fprintf('最大速度: vmax=%.4f\n', max(vmag));
fprintf('剪切层速度: u_upper_shear=%.4f, u_lower_shear=%.4f\n', ...
    mean(vel(abs(pos(:,2) - 0.75) < 0.05, 1)), mean(vel(abs(pos(:,2) - 0.25) < 0.05, 1)));
fprintf('密度范围: [%.4f, %.4f]\n', min(rho), max(rho));
fprintf('压力范围: [%.4f, %.4f]\n', min(p), max(p));

fprintf('\n可视化完成!\n');
