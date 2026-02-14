% 测试初始条件
clear; clc;

% 参数
Lx = 1.0; Ly = 1.0; dp = 0.005;
rho1 = 1.0; rho2 = 2.0;
v1 = 0.5; v2 = -0.5;
delta = 0.025; delta_y = 0.01; lambda = 0.5;

% 派生参数
rho_m = (rho1 - rho2) / 2.0;
v_m = (v1 - v2) / 2.0;
k_w = 2.0 * pi / lambda;

% 生成粒子
x_fluid = (dp/2 : dp : Lx - dp/2)';
y_fluid = (dp/2 : dp : Ly - dp/2)';
[X_fluid, Y_fluid] = meshgrid(x_fluid, y_fluid);
pos = [X_fluid(:), Y_fluid(:)];
n_total = size(pos, 1);

vel = zeros(n_total, 2);
rho = zeros(n_total, 1);

% 初始化
for i = 1:n_total
    x = pos(i, 1);
    y = pos(i, 2);
    
    if y >= 0.0 && y < 0.25
        rho_val = rho1 - rho_m * exp((y - 0.25) / delta);
        vx_base = v1 - v_m * exp((y - 0.25) / delta);
    elseif y >= 0.25 && y < 0.5
        rho_val = rho2 + rho_m * exp((0.25 - y) / delta);
        vx_base = v2 + v_m * exp((0.25 - y) / delta);
    elseif y >= 0.5 && y < 0.75
        rho_val = rho2 + rho_m * exp((y - 0.75) / delta);
        vx_base = v2 + v_m * exp((y - 0.75) / delta);
    else
        rho_val = rho1 - rho_m * exp((0.75 - y) / delta);
        vx_base = v1 - v_m * exp((0.75 - y) / delta);
    end
    
    vy_perturbation = delta_y * sin(k_w * x);
    
    rho(i) = rho_val;
    vel(i, 1) = vx_base;
    vel(i, 2) = vy_perturbation;
end

% 统计
fprintf('初始条件统计:\n');
fprintf('外层速度: u_upper=%.4f, u_lower=%.4f\n', ...
    mean(vel(pos(:,2) > 0.9, 1)), mean(vel(pos(:,2) < 0.1, 1)));
fprintf('内层速度: u_center=%.4f\n', mean(vel(abs(pos(:,2) - 0.5) < 0.05, 1)));
fprintf('最大速度: vmax=%.4f\n', max(vecnorm(vel, 2, 2)));
fprintf('密度范围: [%.4f, %.4f]\n', min(rho), max(rho));

% 可视化
figure('Position', [100, 100, 1400, 400]);
subplot(1,3,1);
scatter(pos(:,1), pos(:,2), 9, vel(:,1), 'filled');
colorbar; title('u_x'); axis equal; xlim([0,Lx]); ylim([0,Ly]);

subplot(1,3,2);
scatter(pos(:,1), pos(:,2), 9, vel(:,2), 'filled');
colorbar; title('u_y'); axis equal; xlim([0,Lx]); ylim([0,Ly]);

subplot(1,3,3);
scatter(pos(:,1), pos(:,2), 9, rho, 'filled');
colorbar; title('rho'); axis equal; xlim([0,Lx]); ylim([0,Ly]);

saveas(gcf, 'initial_conditions.png');
fprintf('图像已保存: initial_conditions.png\n');
