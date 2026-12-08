// Central Bank Digital Currency: Demand Shocks and Optimal Monetary Policy
// This file: define variables and parameters


//-------------------------------------------------------------------------
// 1. Variables
//-------------------------------------------------------------------------

var
    // Allocation
    c  (long_name = 'Consumption')
    l  (long_name = 'Hours worked')
    y  (long_name = 'Output')
    k  (long_name = 'Capital')
    kh (long_name = 'Capital, household')
    kb (long_name = 'Capital, bank')
    I  (long_name = 'Gross investments')
    In (long_name = 'Net investments')

    // Assets
    z   (long_name = 'Liquidity')
    n   (long_name = 'Bank deposits')
    m   (long_name = 'CBDC')
    r   (long_name = 'Bank reserves')
    zet (long_name = 'Reserves-to-deposits ratio')

    // Prices
    xz  (long_name = 'Cost of liquidity')
    xn  (long_name = 'Bank deposit spread')
    xm  (long_name = 'CBDC spread')
    xr  (long_name = 'Reserve spread')
    pi  (long_name = 'Inflation')
    pir (long_name = 'Reset inflation')
    Rk  (long_name = 'Capital return')
    w   (long_name = 'Wage')
    gam (long_name = 'Retailers marginal cost')
    q   (long_name = 'Price of capital')
    vp  (long_name = 'Price dispersion')

    // Policy
    g  (long_name = 'Government spending')
    Rm (long_name = 'CBDC rate')
    R  (long_name = 'Nominal rate')

    // Others
    oc  (long_name = 'Omega')
    ome (long_name = 'Bank unit cost')
    d   (long_name = 'Bank profits')
    s   (long_name = 'Relative weight s')
    x1  (long_name = 'x1')
    x2  (long_name = 'x2')
    U   (long_name = 'Welfare')

    // AR(1) processes
    h    (long_name = 'Preference shifter')
    lam  (long_name = 'Relative liquidity benefit')
    eps  (long_name = 'Inv. elasticity of substitution between n and m')
    a    (long_name = 'Productivity')
    etta (long_name = 'Inv. elasticity of substitution between y_t^i')

    // Steady state
;


//-------------------------------------------------------------------------
// 2. Shocks
//-------------------------------------------------------------------------

varexo
    eh  (long_name = 'Preference shock')
    el  (long_name = 'Lambda shock')
    ee  (long_name = 'Epsilon shock')
    ea  (long_name = 'Productivity shock')
    eet (long_name = 'Cost push shock')
    eg  (long_name = 'Government spending shock')
    eR  (long_name = 'Monetary policy shock')
;


//-------------------------------------------------------------------------
// 3. Parameters
//-------------------------------------------------------------------------

parameters

    // Households
    bet  (long_name = 'Discount factor')
    sig  (long_name = 'Inv. intertemporal elasticity of substitution')
    psii (long_name = 'Inv. intratemporal elasticity of substitution between c and z')
    v    (long_name = 'Utility share of z')
    iot  (long_name = 'Inv. Frisch elasticity')
    xii  (long_name = 'Disutility of labor')
    hs   (long_name = 'Steady state preference shifter')
    lams (long_name = 'Steady state relative liquidity benefit')
    epss (long_name = 'Steady state inv. intratemporal elasticity of substitution between n and m')

    // Banks
    phii (long_name = 'Bank operating cost parameter 1')
    vphi (long_name = 'Bank operating cost parameter 2')
    eq   (long_name = 'Fixed bank equity')

    // Firms
    alp  (long_name = 'Capital share of output')
    del  (long_name = 'Capital depreciation')
    the  (long_name = 'Probability of fixed price')
    thc  (long_name = 'Investment adjustment cost')
    as   (long_name = 'Steady state productivity')
    etas (long_name = 'Steady state inv. elasticity of substitution between y_t^i')

    // Government
    gs   (long_name = 'Steady state government spending')
    Rrs  (long_name = 'Steady state reserve rate')
    xrs  (long_name = 'Steady state reserve spread')
    pis  (long_name = 'Price inflation target')
    mur  (long_name = 'Marginal cost of issuing reserves')
    mum  (long_name = 'Marginal cost of issuing CBDC')
    rhR  (long_name = 'Interest smoothing, nominal rate')
    thp  (long_name = 'Response to inflation, nominal rate')
    thy  (long_name = 'Response to output growth, nominal rate')
    Rms  (long_name = 'Steady state CBDC rate')
    rhRm (long_name = 'Interest smoothing, CBDC rate')
    thpm (long_name = 'Response to inflation, CBDC rate')
    thym (long_name = 'Response to output growth, CBDC rate')

    // AR(1) processes
    rhh  (long_name = 'Persistence of preference shifter')
    rhl  (long_name = 'Persistence of lambda')
    rhe  (long_name = 'Persistence of epsilon')
    rha  (long_name = 'Persistence of productivity')
    rhet (long_name = 'Persistence of eta')
    rhg  (long_name = 'Persistence of gov. spending')

    // Shock standard deviations
    eh_std  (long_name = 'Preference shock')
    el_std  (long_name = 'Lambda shock')
    ee_std  (long_name = 'Epsilon shock')
    ea_std  (long_name = 'Productivity shock')
    eet_std (long_name = 'Cost push shock')
    eg_std  (long_name = 'Government spending shock')
    eR_std  (long_name = 'Monetary policy shock')

    // Targets
;

parameters xms thpx thyx rhX;
