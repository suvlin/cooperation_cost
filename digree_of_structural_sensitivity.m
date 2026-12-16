%structural sensitivity 
%code for the epsilon nbd of a given function 
%p = 0:0.0000001:2.5;
ep = 0.1;
a_1 = 3.05; 
b_1 = 2.68;
a_2 = 0.99;
b_2 = 1.48;
% h_hol = ((a_1)*p)./(1+(b_1)*p);
% h_tan = (a_2).*tanh((b_2).*p);
% h_ep = h_tan + ep;
% h_ep1 = max(h_tan - ep,0);
% plot(p,h_hol,p,h_tan,p,h_ep,'B--',p,h_ep1,'B--')
%finding the region of p* in (p_1,p_2)
%finding the intersection points between m/k and h_ep
m = 0.1;
k = 0.3;
m_k = m./k;
h_hol = @(p)((a_1).*p)./(1+((b_1).*p)) ;


%%




%how to find the ep_q nbd of the given curve
% code of parallel curve
% Define the equation of the circle
num=100;
plot1 = zeros(1,num);
plot2 = zeros(1,num);
y1 = zeros(num);
y2 = zeros(num);
dy1_dx = zeros(num);
dy2_dx = zeros(num);
A1 = zeros(num);
A2 = zeros(num);
a = linspace(0.01,3,num);
h_hol = @(p)((a_1).*p)./(1+((b_1).*p)) ;
b = h_hol(a);
Mx = zeros(1,num);
mn = zeros(1,num);
In1 = zeros(1,num);
In2 = zeros(1,num);
%%
% r = 0.1; % radius
% % b1 = h_hol(a)-r;
% % b2 = h_hol(a)+r;
% 
% for i= 1:1:num
%     x1 = max(0,a(i)-r);
%     x2 = a(i)+r;
%     x = linspace(x1, x2,num); % generate x values
% % Equation of the circle: x^2 + y^2 = r^2
% y1(i,:) = b(i)+sqrt(abs(r.^2 - ((x-a(i)).^2)));
% y2(i,:) = b(i)-sqrt(abs(r.^2 - ((x-a(i)).^2)));
% %plot(a,y1(i,:),a,y2(i,:))
% dy1_dx(i,:) = -(x-a(i)) ./ (y1(i,:)-b(i));
% dy2_dx(i,:) = -(x-a(i)) ./ (y2(i,:)-b(i));
% A1(i,:) = abs(dy1_dx(i,:) - ((a_1)./(((1+(b_1).*(a(i)))).^2)));
% A2(i,:) = abs(dy2_dx(i,:) - ((a_1)./(((1+(b_1).*(a(i)))).^2)));
% [Mx(i),In1(i)] = min(A1(i,:));
% x_ep1(i) = x(In1(i));
% [mn(i),In2(i)] = min(A2(i,:));
% x_ep2(i) = x(In2(i));
% h_new_ep1(i) = max(0,b(i)+sqrt((r.^2 - ((x(In1(i))-a(i)).^2))));
% h_new_ep2(i) = max(0,b(i)-sqrt((r.^2 - ((x(In2(i))-a(i)).^2))));
% end
% %plot(a,y1,a,y2)
% plot(x_ep1,h_new_ep1)
% hold on
% plot(x_ep2,h_new_ep2)
% hold on
% % % a = linspace(0.01,3,50)
% % % a = p_0;
% % % b = h_hol(p_0);
% % % r = 0.1; % radius
% % % b1 = h_hol(p_0)-r;
% % % b2 = h_hol(p_0)+r;
% % % x1 = a-r;
% % % x2 = a+r;
% % % x = linspace(x1, x2, 10000); % generate x values
% % 
% % % Equation of the circle: x^2 + y^2 = r^2
% % % y1 = b+sqrt(r.^2 - ((x-a).^2));
% % % y2 = b-sqrt(r.^2 - ((x-a).^2));
% % % Calculate the derivative dy/dx
% % dy1_dx(i,:) = -(x-a(i)) ./ (y1(i,:)-b(i));
% % dy2_dx(i,:) = -(x-a(i)) ./ (y2(i,:)-b(i));
% % % Plot the circle
% % %figure;
% % %plot(x, dy1_dx,x,-dy2_dx, 'b', 'LineWidth', 2);
% % A1(i,:) = abs(dy1_dx(i,:) - ((a_1)./(((1+(b_1).*(a(i)))).^2)));
% % A2(i,:) = abs(dy2_dx(i,:) - ((a_1)./(((1+(b_1).*(a(i)))).^2)));
% % % Example array
% % [minValue, minIndex] = min(A1(i,:));
% % [minValue1, minIndex12] = min(A2(i,:));
% % disp(['Minimum value: ', num2str(minValue)]);
% % disp(['Position of the minimum element: ', num2str(minIndex)]);
% % disp(['Minimum value: ', num2str(minValue1)]);
% % disp(['Position of the minimum element: ', num2str(minIndex1)]);
% % A_ep1 = x(minIndex);
% % plot1(i) = b(i)+sqrt(r.^2 - ((A_ep1-a(i)).^2));
% % A_ep2 = x(minIndex1);
% % plot2(i) = b(i)+sqrt(r.^2 - ((A_ep2-a(i)).^2));
% % %plot(i,y1(i),i,y2(i))
% % end
% % plot(x,y1,x,y2)
% % 
% % 
% % hold on;
% % 
% % % Plot the derivative at each point
% % % quiver(x, y, ones(size(x)), dy_dx, 'r', 'MaxHeadSize', 0.1, 'LineWidth', 1.5);
% % % 
% % % title('Circle and Derivative at Each Point');
% % % xlabel('x');
% % % ylabel('y');
% % % legend('Circle', 'Derivative (\frac{dy}{dx})');








%%



%h_tan = @(p) (a_2).*tanh((b_2).*p);
h_ep = @(p)((h_hol(p)) + ep);
h_ep1 = @(p)(max((h_hol(p) - ep),0));
%fplot(h_ep,[0 3],'R--'); hold on; fplot(h_ep1,[0 3],'R--');hold on; 
fplot(h_hol,[0 3],'M--');hold on; fplot(m_k,[0 3],'G--');% for a continuous plot
fun1 = @(p)(h_ep(p) - m_k);
fun2 = @(p)(h_ep1(p) - m_k);
fun3 = @(p)(h_hol(p) - m_k);
p_0 = (m./k)./((a_1)-((b_1).*(m./k)));%equilibrium point of the main function
p12 = fzero(fun1,0)
p22 = fzero(fun2,0.3)
p2 = p_0 + ep
p1 = max(p_0 - ep,0)
p3 = fzero(fun3,0.15)%for solving the x coordinate intersecting point near to the point 0
%defineing derivative of the function
n=num;
%equilibrium_values = zeros(1,n);
good_p = zeros(1,n);
j = 1;
bad_p = zeros(1,n);
s = 1;
% stab_p = zeros(1,n);
% unstab_p = zeros(1,n);
%A = -70%-2.*((a_1).*(b_1))./((1+(b_1).*p_0).^3);
% define the minimum value of some function
% Define the function to minimize
fun = @(p) -2.*((a_1).*(b_1))./((1+(b_1).*p).^3);

% Define the range for x
lower_bound = p1;
upper_bound = p2;

% Use fminbnd to find the minimum value and corresponding x
[x_min, f_min] = fminbnd(fun, lower_bound, upper_bound);

% Display the result
disp(['Minimum value: ', num2str(f_min)]);
disp(['Value of x at the minimum: ', num2str(x_min)]);
A = f_min;
fix_p = linspace(p1,p2,n);
%condition to check the stability of the equilibrium point
%K = linspace(0.0001,5,n);
V = zeros(1,n);
del = zeros(1,n);
DP = -17;
    
   for i=1:1:n   %possible equilibrium points
      % DP = (a_1)./(((1+((b_1).*(fix_p(i)))).^2));
           %p varies on the interval
           p_interval = linspace(0,5,n);
           tan_cond1 = @(p) (m./k)+((DP).*(p - fix_p(i))); %conditions for the feasible dp
           tan_cond2 = @(p) (m./k)+((DP).*(p - fix_p(i)))+((1/2).*A.*(p - fix_p(i)).^2);%conditions for the feasible dp
           tan_cond3 = @(p) (m./k)-((DP).*(fix_p(i)))+((1/2).*A.*((fix_p(i)).^2));%conditions for the feasible dp 
           y1 = h_ep1(p_interval);
           y2 = h_ep(p_interval);
           h1 = tan_cond1(p_interval);
           h2 = tan_cond2(p_interval);
           h3 = tan_cond3(p_interval);  
          if all(y1 < h1) && all(h2 < y2) && all(h3 < 0)
            good_p(j) = fix_p(i);
               j = j+1;
          else
              bad_p(s) = fix_p(i);
              s = s+1;
          end
   end
   stab_p = zeros(n);
   unstab_p = zeros(n);
   K_interval = linspace(0,5,n);
   
  for w = 1:1:n
             q = 1;
             for i = 1:1:n
              %DP = (a_1)./(((1+(b_1).*(good_p(i))).^2));   
              %stab_cond = ((m./k).*(1-(2.*(good_p(i)))./K(w))) - ((DP).*(good_p(i)).*(1-(good_p(i)./K(w))));
              if ((((m./k).*(1-((2.*(good_p(i)))./(K_interval(w))))) - ((DP).*(good_p(i)).*(1-((good_p(i))./K_interval(w))))) < 0)
                stab_p(w,q) = good_p(i);
                q = q+1;
              else
                unstab_p(w,q) = good_p(i);
                q = q+1;
              end
             end
  end
%find prob by numbers 

     %  volume_stab = %nnz(stab_p);
   %volume_total 
   nonzero_good_p = good_p(good_p ~= 0);
   volume_total = max(nonzero_good_p)- min(nonzero_good_p);
              
% Create a sample array
volume_elements = zeros(1,n);
nonzero_elements = zeros(1,n);
for i = 1:1:n
    array = stab_p(i,:);
    if all(array == 0)
        volume_elements(i) = 0;
         V(i) = (volume_elements(i))./(volume_total);   
               del(i) = 4.*V(i).*(1-V(i));
    else
   % Find the nonzero elements
    nonzero_elements = array(array ~= 0);
    % Find the maximum and minimum nonzero values
     max_nonzero = max(nonzero_elements);
     min_nonzero = min(nonzero_elements);
     volume_elements(i) = (max_nonzero - min_nonzero);
      V(i) = (volume_elements(i))./(volume_total);   
       del(i) = 4.*V(i).*(1-V(i));
     
    end 

end

% % Display the results
% disp(['Maximum nonzero value: ', num2str(max_nonzero)]);
% disp(['Minimum nonzero value: ', num2str(min_nonzero)]);
% 

% Plot the array with respect to the variable x
 plot(K_interval,del)

% Add labels and a title
xlabel('K')
ylabel('del')
title('Degree of structural sensitivity with Respect to K')

% % Plot the function and the minimum point
% x_values = linspace(lower_bound, upper_bound, 100);
% y_values = fun(x_values);
% 
% figure;
% plot(x_values, y_values, 'LineWidth', 2);
% hold on;
% plot(x_min, f_min, 'ro', 'MarkerSize', 10);
% xlabel('x');
% ylabel('f(x)');
% title('Plot of the Function and Minimum Point');
% legend('Function', 'Minimum Point');
% grid on;
hold on;
%%




%%








