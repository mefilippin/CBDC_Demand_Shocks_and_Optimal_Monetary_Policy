// Central Bank Digital Currency: Demand Shocks and Optimal Monetary Policy
// This file: model equations





//-------------------------------------------------------------------------
// 1. Model equations
//-------------------------------------------------------------------------

model;

    #Rs = STEADY_STATE(R);
    #Is = STEADY_STATE(I);
    #ys = STEADY_STATE(y);
    #sdf = bet*(c(+1)^(-sig)*oc(+1)*h(+1))/(c^(-sig)*oc*h);

    // Households
    [name = 'Consumption Euler equation']
    1 = sdf*(R/pi(+1));

    [name = 'Captial Euler equation']
    1 = sdf*(Rk(+1) + (q(+1)-del)/q);

    [name = 'Labor supply condition']
    xii*l^iot = w*c^(-sig)*oc;

    [name = 'Liquidty']
    z = c*(v/((1-v)*xz))^(1/psii);

    [name = 'Deposits']
    n = z*(xz/xn)^(1/eps);

    [name = 'CBDC']
    m = z*(lam*xz/xm)^(1/eps);

    [name = 'Cost of liquidty']
    xz = (xn*xm)/(lam^(1/eps)*xn^((1-eps)/eps)+xm^((1-eps)/eps))^(eps/(1-eps));

    [name = 'Omega']
    oc = (1-v)^((1-sig)/(1-psii))*(1+(v/(1-v))^(1/psii)*xz^(1-1/psii))^((psii-sig)/(1-psii));

    // Banks
    [name = 'Deposit spread']
    @#if Banks == "MBANK"
        xn - xn*((1-s)/psii+s/eps)^(-1) = phii*vphi*zet^(1-vphi);
    @#elseif Banks == "CBANK"
        xn = phii*vphi*zet^(1-vphi);
    @#else
        @#error "Banking structure not correctly specified"
    @#endif

    [name = 'Relative weight s']
    s = lam^(1/eps)*(xz/xm)^((1-eps)/eps);

    [name = 'Bank unit cost']
    ome = phii*zet^(1-vphi);

    [name = 'Liquidity ratio']
    zet = (xr/(phii*(vphi-1)))^(-1/vphi);

    [name = 'Reserves']
    r = zet*n;

    [name = 'Bank balance sheet']
    q*kb + r = n + eq;

    [name = 'Bank profits']
    d = q(-1)*kb(-1)*Rk + r(-1)*( (1-xr(-1))*R(-1) )/pi + (q-del)*kb(-1) - n(-1)*( (1-xn(-1))*R(-1) )/pi - eq - n*ome;

    // Intermediate good firms
    [name = 'Capital demand']
    Rk = (a*alp*gam*(k(-1)/l)^(alp-1))/q(-1);

    [name = 'Labor demand']
    w = a*(1-alp)*gam*(k(-1)/l)^alp;

    // Retail firms
    [name = 'Price setting']
    pir = (1/(1-etta))*pi*(x1/x2);

    [name = 'x1']
    x1 = c^(-sig)*oc*y*gam + the*bet*pi(+1)^(1/etta)*x1(+1);

    [name = 'x2']
    x2 = c^(-sig)*oc*y + the*bet*pi(+1)^(1/etta-1)*x2(+1);

    // Capital producers
    [name = 'Price of capital']
    q = 1+(thc/2)*(log((In+Is)/(In(-1)+Is)))^2+thc*log((In+Is)/(In(-1)+Is))-sdf*thc*log((In(+1)+Is)/(In+Is))*((In(+1)+Is)/(In+Is));

    [name = 'Net investments']
    In = I - del*k(-1);

    // Government
    [name = 'Taylor rule']
    log(R) = (1-rhR)*log(Rs) + rhR*log(R(-1)) + (1-rhR)*(thp*log(pi/pis)+thy*log(y/ys)) + eR*eR_std;

    @#if Policy == "fixed_rate"
    [name = 'Non-interest-bearing CBDC']
    Rm = Rms;
    @#elseif Policy == "constant_spread"
    [name = 'Constant CBDC opportunity-cost spread']
    Rm = (1-xms)*R;
    @#elseif Policy == "logit_spread"
    [name = 'Logit CBDC opportunity-cost spread rule']
    log(xm/(1-xm)) = (1-rhX)*log(xms/(1-xms)) + rhX*log(xm(-1)/(1-xm(-1)))
        + (1-rhX)*(thpx*log(pi/pis)+thyx*log(y/ys));

    @#else
    @#error "Unknown CBDC policy"
    @#endif

    [name = 'CBDC spread']
    xm = 1 - Rm/R;

    [name = 'Reserve spread']
    xr = xrs;

    // Aggregate conditions
    [name = 'Capital market clearing']
    k = kh + kb;

    [name = 'Aggregate resource constraint']
    c + g + I = y - (thc/2)*(log((In+Is)/(In(-1)+Is)))^2*(In+Is) - m*mum - n*(ome+zet*mur);

    [name = 'Output']
    y = a*k(-1)^alp*l^(1-alp)/vp;

    [name = 'Price dispersion']
    vp = (1-the)*(pi/pir)^(1/etta) + pi^(1/etta)*the*vp(-1);

    [name = 'Aggregate price dynamics']
    pi^(1-1/etta) = (1-the)*pir^(1-1/etta)+the;

    [name = 'Capital law of motion']
    k = k(-1) + In;

    U = ( log( ((1-v)*c^(1-psii)+v*z^(1-psii))^(1/(1-psii)) ) - xii*l^(1+iot)/(1+iot) )*h + bet*U(+1); // Only if sig=1

    // AR(1) processes
    [name = 'Preference shifter']
    log(h) = (1-rhh)*log(hs) + rhh*log(h(-1)) + eh*eh_std;

    [name = 'Lambda']
    log(lam) = (1-rhl)*log(lams) + rhl*log(lam(-1)) + el*el_std;

    [name = 'Epsilon']
    log(eps) = (1-rhe)*log(epss) + rhe*log(eps(-1)) + ee*ee_std;

    [name = 'Productivity']
    log(a) = (1-rha)*log(as) + rha*log(a(-1)) + ea*ea_std;

    [name = 'Markup']
    log(etta) = (1-rhet)*log(etas) + rhet*log(etta(-1)) + eet*eet_std;

    [name = 'Government spending']
    log(g) = (1-rhg)*log(gs) + rhg*log(g(-1)) + eg*eg_std;

    @#ifdef CALIBRATE
        z_y = z/y;
        m_n = m/n;
        r_n = r/n;
        kb_k = kb(-1)/k(-1);
        g_y = g/y;
    @#endif

end;
