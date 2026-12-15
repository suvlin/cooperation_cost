% Load each .fig file invisibly
fig1 = openfig('C:\Users\SUVRANIL\Pictures\Camera Roll\suvranil theta new23\biplab_fig\structure\structural_sensitivity_diff_fear_0.05_new.fig', 'invisible');
fig2 = openfig('C:\Users\SUVRANIL\Pictures\Camera Roll\suvranil theta new23\biplab_fig\structure\structural_sensitivity_diff_fear_0.5_new2.fig', 'invisible');
fig3 = openfig('C:\Users\SUVRANIL\Pictures\Camera Roll\suvranil theta new23\biplab_fig\structure\structural_sensitivity_diff_fear_5_new3.fig', 'invisible');

% Extract axes from each figure
ax1 = get(fig1, 'CurrentAxes');
ax2 = get(fig2, 'CurrentAxes');
ax3 = get(fig3, 'CurrentAxes');

% Extract plot objects from each axis
lines1 = get(ax1, 'Children');
lines2 = get(ax2, 'Children');
lines3 = get(ax3, 'Children');

% Create a new figure window for subplotting
figure;

% --- Subplot 1 ---
subplot(1,3,1);
copyobj(lines1, gca);
title('Fear = 0.05');
xlabel('Stationary density P*');
ylabel('DP at P*');
grid on;

% --- Subplot 2 ---
subplot(1,3,2);
copyobj(lines2, gca);
title('Fear = 0.5');
xlabel('Stationary density P*');
ylabel('DP at P*');
grid on;

% --- Subplot 3 ---
subplot(1,3,3);
copyobj(lines3, gca);
title('Fear = 5');
xlabel('Stationary density P*');
ylabel('DP at P*');
grid on;
