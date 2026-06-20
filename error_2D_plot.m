% Error plot
clear; clc;
close all;
format long;

dirname={ 'example03_multi_2_2D_First_Order_in_Time_reference/'
    'example09_multi_2_2D_BDF_in_Time_reference/'
    'example03_multi_3_2D_First_Order_in_Time_reference/'
    'example09_multi_3_2D_BDF_in_Time_reference/'
    'example03_multi_4_2D_First_Order_in_Time_reference/'
    'example09_multi_4_2D_BDF_in_Time_reference/'
    };

% Space: Domain and N
domain.left   = 0;
domain.right  = 2*pi;
domain.bottom = 0;
domain.top    = 2*pi;

Lx = domain.right - domain.left;
Ly = domain.top   - domain.bottom;

% Parameters
para.epsilon = 6*pi/128;
para.M = 0.1;
para.M_a  = 0.1;
para.M_b  = 0.1;
para.M_c  = 0.1;
para.M_d  = 0.1;
para.C_ab = 100;
para.C_ba = 100;
para.C_ac = 100;
para.C_ca = 100;
para.C_ad = 100;
para.C_da = 100;
para.C_bc = 100;
para.C_cb = 100;
para.C_bd = 100;
para.C_db = 100;
para.C_cd = 100;
para.C_dc = 100;
N=128;

M = 2;
newcolors = [
        0   0.447000000000000   0.741000000000000
        0.850000000000000   0.325000000000000   0.098000000000000
        0.929000000000000   0.694000000000000   0.125000000000000
        0.301000000000000   0.745000000000000   0.933000000000000
        0.266000000000000   0.574000000000000   0.188000000000000
        0.494000000000000   0.184000000000000   0.556000000000000
        0.635000000000000   0.078000000000000   0.184000000000000
        ];

n=1;
for kkk = 1:2
    if 1 == kkk
        para.S1 = 0;
        para.S2 = 0;
        para.S3 = 0;
    elseif 2 == kkk
        para.S1 = 10;
        para.S2 = 10;
        para.S3 = 2;
    end

    figure(kkk);

    % set(gcf, 'Position', [100, 100, 800, 500]);
    
    colororder(newcolors)
    
    lineType = {'-','.-','d--','S--','*--','*-','--',':'};
    index_lineType=1;
    for kk = 1:size(dirname,1)
        para.M_a = 0.1;
        name=[char(dirname(kk)),'phi_e',num2str(para.epsilon),...
            'M_a',num2str(para.M_a),'S1=',num2str(para.S1),'Nx=',num2str(N),'Ny=',num2str(N)];
        A = readtable([name,'.txt']);
        dt_array  = A.dt_array;
        error_phi = A.error_phi;

        if 1 == kk
            if 1 == kkk
                shift_1st  = dt_array./2;
                shift_BDF2 = dt_array.^2*2;
            else
                shift_1st  = dt_array*6;
                shift_BDF2 = dt_array.^2*50;
            end

            ax=loglog(dt_array,shift_1st,'k-.','linewidth',3);
            hold on;
            grid on;
            ax=loglog(dt_array,shift_BDF2,'k:','linewidth',3);
            set(gca,'XMinorGrid','on','YMinorGrid','off','XMinorTick','on','YMinorTick','off');
        end

        if 1 == kk || 2 == kk
            linewidth = 6;
        else
            linewidth = 3;
        end
        loglog(dt_array,error_phi(:,1),lineType{index_lineType}, 'markersize',15,'linewidth',linewidth);

        % ylim([10e-11/5 10e-2/5])
        % yticks([10e-10 10e-8 10e-6 10e-4])

        index_lineType = index_lineType + 1;


        %     loglog(dt_array,error_phi(:,1),'S-', 'markersize',12,'linewidth',3);
        %     loglog(dt_array,error_uv(:,1),'<-', 'markersize',12,'linewidth',3);
        %     loglog(dt_array,error_u(:,1),'.-', 'markersize',30,'linewidth',3);
        %     loglog(dt_array,error_p(:,1),'*-', 'markersize',10,'linewidth',3);
        %     loglog(dt_array,erroru(:,3),'--', 'markersize',30,'linewidth',3.5);
        %     loglog(dt_array,errorv(:,3),':', 'markersize',10,'linewidth',3)


%             xlim([10e-4/4 10e-3])
%             if n==1
%                 ylim([10e-11 10e-5/1])
%             end
%             if n==2
%                 ylim([10e-11 10e0*0.2])
%             end

            % xlim([10e-7 10e-5])
            if n==1
                ylim([10e-10 10e-3/5])
            end
            if n==2
                ylim([10e-10 10e-3])
            end
            yticks([10e-10 10e-8 10e-6 10e-4])
    end
    legend({'$\mathcal{O}(\delta t)$', '$\mathcal{O}(\delta t^2)$',...
        'Error\_$\phi$: multi2-1st', 'Error\_$\phi$: multi2-BDF','Error\_$\phi$: multi3-1st', ...
        'Error\_$\phi$: multi3-BDF', 'Error\_$\phi$: multi4-1st', 'Error\_$\phi$: multi4-BDF'}, ...
        'Interpreter','latex','Location','northoutside','NumColumns', 3,'Fontsize',9,'Orientation', 'horizontal');
    xlabel('Time step $\delta t$','Interpreter','latex');
    ylabel('$L^2$ error','Interpreter','latex');
    set(gca,'FontSize',22);
    set(gca,'linewidth',1.1)


    figure_FontSize=24;
    set(get(gca,'XLabel'),'FontSize',figure_FontSize);
    set(get(gca,'YLabel'),'FontSize',figure_FontSize);
    set(findobj('FontSize',10),'FontSize',figure_FontSize); %这4句是将字体大小改为8号字，在小图里很清晰

    % set(gca, 'Position', [0.15, 0.2, 0.75, 0.65]);
    % set(gca, 'Position', [0.15, 0.2, 0.75, 0.55]);
    
    figname1 = ['C:\Users\Administrator\Desktop\figure_vesicle_03_multi_vesicles\error_',num2str(n),'.png'];
    print(figname1,'-dpng', '-r300')

    n = n+1;

end

