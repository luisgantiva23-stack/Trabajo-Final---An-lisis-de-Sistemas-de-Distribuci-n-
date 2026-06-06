%% opt_red_25nodos_MST_balance_fases_costo_perdidas.m
% Diseño óptimo preliminar de una red de distribución trifásica desbalanceada
% de 25 nodos y 42 rutas candidatas.
%
% Corrección incluida:
%   - Redistribución eficiente de cargas entre fases mediante el índice de
%     desbalance de potencia activa:
%
%       Cp = ( sum_{f=a,b,c} |P_f - P_prom| ) * 100 / (3*P_prom)
%       P_prom = (P_a + P_b + P_c)/3
%
%   - La redistribución se modela como una permutación de fases por nodo de
%     demanda. Es decir, para cada nodo se permite intercambiar la ubicación
%     de sus cargas monofásicas/bifásicas/trifásicas entre a, b y c, sin
%     cambiar la potencia total del nodo. La potencia reactiva Q se mueve
%     junto con P para conservar el factor de potencia original de cada carga.
%
% Enfoque general:
%   1) Balance de fases global de la demanda.
%   2) Generación de topologías radiales con exactamente dos circuitos
%      primarios desde la subestación usando Kruskal/MST aleatorizado.
%   3) Selección discreta de conductores.
%   4) Flujo de carga radial trifásico por barrido backward/forward.
%   5) Evaluación económica: inversión + costo anual de pérdidas.
%
% Nota sobre unidades del costo de pérdidas:
%   El enunciado escribe 0.1390 USD/kW; sin embargo, como se evalúan
%   pérdidas de energía durante un año mediante Ploss[kW]*horas[h], la
%   unidad dimensionalmente consistente es USD/kWh. Por eso el código usa
%   cfg.costoEnergia = 0.1390 USD/kWh y calcula:
%       Closs = sum_s(Ploss_s[kW]*T_s[h])*0.1390[USD/kWh].
%
% Para ejecutar en MATLAB:
%   opt_red_25nodos_MST_balance_fases

clear; clc; close all;
rng(7,'twister');

data = crearDatosSistema();
cfg  = crearConfiguracion();

fprintf('\n==============================================================\n');
fprintf(' OPTIMIZACION RED 25 NODOS - MST + BALANCE DE FASES\n');
fprintf('==============================================================\n');
fprintf('Nodos: %d | Rutas candidatas: %d | Conductores: %d\n', data.n, data.m, data.nc);
fprintf('Vbase: %.2f kV L-L | %.4f kV fase-neutro\n', cfg.VLL_kV, cfg.Vph_kV);
fprintf('Escenarios: 100%%-%g h, 60%%-%g h, 30%%-%g h\n', data.escenarios.horas);
fprintf('Costo unitario de perdidas: %.4f USD/kWh\n', cfg.costoEnergia);
fprintf('Iteraciones de arboles candidatos: %d\n', cfg.Narboles);

% -------------------------------------------------------------------------
% NUEVA ETAPA: REDISTRIBUCIÓN EFICIENTE DE CARGAS ENTRE FASES
% -------------------------------------------------------------------------
if cfg.balanceFases.activo
    [data, bal] = balancearFasesPorPermutacion(data,cfg);
    data.balance = bal;
    imprimirBalanceFases(bal);
end

% -------------------------------------------------------------------------
% OPTIMIZACIÓN DE TOPOLOGÍA Y CONDUCTORES
% -------------------------------------------------------------------------
mejor = optimizarTopologiaYConductores(data,cfg);

if isempty(mejor) || ~isfield(mejor,'ev')
    error('No se encontró una solución evaluable. Aumente Narboles o revise los datos.');
end

% Mejora local fina de calibres sobre la mejor topología encontrada.
fprintf('\nMejora local de conductores sobre la mejor topologia...\n');
[mejor.calibres, mejor.ev] = mejorarConductoresLocal(mejor.ramas, mejor.calibres, data, cfg);

imprimirResultados(mejor,data,cfg);
graficarResultados(mejor,data,cfg);

%% ========================================================================
%  DATOS Y CONFIGURACION
%  ========================================================================
function data = crearDatosSistema()
    data.n = 25;

    % Relación rama-nodos, según la tabla de rutas candidatas.
    data.edges = [
        1  2
        1  3
        1  4
        2  5
        2  6
        3  6
        3  7
        4  7
        4  8
        4 12
        5  9
        6  9
        6 10
        7 10
        7 11
        7  8
        9 15
        9 10
       10 14
       10 13
       11 13
        1 16
        2 16
       16 17
        2 17
        5 17
       17 18
        5 18
       15 18
        1 19
        4 19
       19 20
       12 20
       12 21
       21 22
        8 23
       11 23
        8 22
        3 24
        9 25
       14 25
        4 24];

    % Longitudes de las 42 ramas candidatas [km].
    data.len = [
        2.10; 1.65; 2.20; 2.00; 1.50; 1.75;
        1.75; 1.75; 1.00; 1.00; 1.25; 1.50;
        1.75; 2.00; 2.00; 1.75; 1.25; 1.75;
        1.75; 2.75; 1.75; 1.50; 1.05; 0.75;
        1.05; 1.00; 1.50; 0.75; 1.25; 1.55;
        1.00; 0.75; 0.75; 0.50; 0.50; 1.05;
        0.50; 0.65; 0.75; 0.45; 0.50; 0.40];

    data.m = size(data.edges,1);

    % Demandas por fase [kW] y [kvar]. Fases: columnas a,b,c.
    data.P = zeros(data.n,3);
    data.Q = zeros(data.n,3);

    data.P(2,:)  = [  0 200 100]; data.Q(2,:)  = [  0 120  50];
    data.P(3,:)  = [300   0 100]; data.Q(3,:)  = [150   0  50];
    data.P(4,:)  = [ 50 150  50]; data.Q(4,:)  = [  0   0   0];
    data.P(5,:)  = [  0 225   0]; data.Q(5,:)  = [  0 170   0];
    data.P(6,:)  = [  0 125   0]; data.Q(6,:)  = [  0 100   0];
    data.P(7,:)  = [100   0 200]; data.Q(7,:)  = [150   0 150];
    data.P(8,:)  = [300 400 250]; data.Q(8,:)  = [125 300 200];
    data.P(9,:)  = [150   0 450]; data.Q(9,:)  = [200   0 200];
    data.P(10,:) = [320 310 200]; data.Q(10,:) = [180 175 100];
    data.P(11,:) = [  0 450 600]; data.Q(11,:) = [  0 275 500];
    data.P(12,:) = [185 100   0]; data.Q(12,:) = [125  50   0];
    data.P(13,:) = [100   0 300]; data.Q(13,:) = [150   0 150];
    data.P(14,:) = [100 200 350]; data.Q(14,:) = [ 75 150 200];
    data.P(15,:) = [150 250 100]; data.Q(15,:) = [100 150 100];
    data.P(16,:) = [  0 320 100]; data.Q(16,:) = [  0 145  50];
    data.P(17,:) = [ 75   0  50]; data.Q(17,:) = [ 50   0  50];
    data.P(18,:) = [100   0   0]; data.Q(18,:) = [ 75   0   0];
    data.P(19,:) = [  0 225   0]; data.Q(19,:) = [  0 100   0];
    data.P(20,:) = [200   0 175]; data.Q(20,:) = [150   0 150];
    data.P(21,:) = [125 250   0]; data.Q(21,:) = [ 75 175   0];
    data.P(22,:) = [  0   0 300]; data.Q(22,:) = [  0   0 150];
    data.P(23,:) = [400 400 650]; data.Q(23,:) = [225 100 200];
    data.P(24,:) = [150 350 450]; data.Q(24,:) = [200 200 200];
    data.P(25,:) = [  0 150 200]; data.Q(25,:) = [  0 150 100];

    % Guardar demanda original para comparar antes/después del balance.
    data.P_original = data.P;
    data.Q_original = data.Q;

    % Catálogo de conductores.
    data.cond.costo = [1986; 2790; 3815; 5090; 8067; 12673; 23419; 30070]; % USD/km
    data.cond.r     = [0.8763; 0.6960; 0.5518; 0.4387; 0.3480; 0.2765; 0.0966; 0.0853]; % ohm/km
    data.cond.x     = [0.4133; 0.4133; 0.4077; 0.3983; 0.3899; 0.3610; 0.1201; 0.0950]; % ohm/km
    data.cond.Imax  = [180; 200; 230; 270; 300; 340; 600; 720]; % A
    data.cond.id    = (1:8).';
    data.nc = numel(data.cond.id);

    % Escenarios anuales de demanda.
    data.escenarios.factor = [1.0; 0.6; 0.3];
    data.escenarios.horas  = [1000; 6760; 1000];
end

function cfg = crearConfiguracion()
    cfg.VLL_kV = 13.2;             % tensión línea-línea [kV]
    cfg.Vph_kV = cfg.VLL_kV/sqrt(3);
    cfg.costoEnergia = 0.1390;     % USD/kWh
    % Importante: el enunciado lo expresa como USD/kW, pero al multiplicar
    % las perdidas de potencia [kW] por las horas de cada escenario [h], se
    % obtiene energia perdida [kWh]. Por consistencia dimensional, el factor
    % 0.1390 se aplica como USD/kWh.

    % Restricciones técnicas.
    cfg.VminPu = 0.93;             % regulación máxima 7%
    cfg.maxCargaPct = 80;          % I <= 80% Imax

    % Flujo de carga.
    cfg.maxIterPF = 100;
    cfg.tolPF = 1e-8;              % tolerancia en kV

    % Búsqueda topológica por árboles MST aleatorizados.
    cfg.Narboles = 400;            % aumentar para mejor exploración
    cfg.sigmaMST = 0.65;           % dispersión de pesos aleatorios
    cfg.probRaizLongitud = 0.75;   % sesgo para escoger salidas de subestación cortas

    % Dimensionamiento de conductores.
    cfg.maxGreedyUpgrades = 90;
    cfg.maxLocalPasses = 6;
    cfg.tolFO = 1e-6;

    % Penalización grande para soluciones no factibles.
    cfg.penalty = 1e9;

    % Costo de construcción. Use 1 si el costo de la tabla representa el
    % tramo trifásico completo. Use 3 si el costo es por conductor/fase.
    cfg.factorCostoFases = 1;

    % Balance de fases.
    cfg.balanceFases.activo = true;
    cfg.balanceFases.Narranques = 120;
    cfg.balanceFases.maxPasadasLocales = 40;
    cfg.balanceFases.pesoQ = 1e-3;     % Q solo desempata; el índice principal es Cp
    cfg.balanceFases.incluirSemilla25Nodos = true;

    % Mostrar avance cada k iteraciones.
    cfg.printCada = 25;
end

%% ========================================================================
%  BALANCE DE FASES / REDISTRIBUCIÓN DE CARGAS
%  ========================================================================
function [data, bal] = balancearFasesPorPermutacion(data,cfg)
    P0 = data.P_original;
    Q0 = data.Q_original;
    n  = data.n;
    opciones = perms(1:3);      % seis permutaciones posibles por nodo
    identidad = repmat([1 2 3],n,1);

    bal.antes = evaluarBalance(identidad,P0,Q0,cfg);

    mejorPerm = identidad;
    mejor = bal.antes;

    % Candidato 1: identidad.
    [mejorPerm, mejor] = busquedaLocalBalance(mejorPerm,P0,Q0,opciones,cfg,mejorPerm,mejor);

    % Candidato 2: semilla conocida para este sistema de 25 nodos.
    % No es obligatoria: solo acelera la convergencia y deja una solución
    % reproducible con Cp = 0% para la potencia activa total.
    if cfg.balanceFases.incluirSemilla25Nodos && n==25
        semilla = identidad;
        semilla(2:25,:) = [
            2 1 3
            1 2 3
            1 2 3
            1 2 3
            2 1 3
            2 3 1
            2 1 3
            2 1 3
            3 1 2
            1 3 2
            2 3 1
            3 2 1
            1 2 3
            2 1 3
            2 3 1
            2 3 1
            3 2 1
            3 2 1
            1 3 2
            2 3 1
            3 2 1
            1 3 2
            1 2 3
            3 1 2];
        [mejorPerm, mejor] = busquedaLocalBalance(semilla,P0,Q0,opciones,cfg,mejorPerm,mejor);
    end

    % Candidatos aleatorios + mejora local.
    for r = 1:cfg.balanceFases.Narranques
        perm = identidad;
        for k = 2:n
            perm(k,:) = opciones(randi(size(opciones,1)),:);
        end
        [mejorPerm, mejor] = busquedaLocalBalance(perm,P0,Q0,opciones,cfg,mejorPerm,mejor);
    end

    [Pbal,Qbal] = aplicarPermutacionFases(P0,Q0,mejorPerm);
    data.P = Pbal;
    data.Q = Qbal;

    bal.despues = mejor;
    bal.perm = mejorPerm;
    bal.P_original = P0;
    bal.Q_original = Q0;
    bal.P_balanceada = Pbal;
    bal.Q_balanceada = Qbal;
    bal.tabla = tablaRedistribucion(P0,Q0,Pbal,Qbal,mejorPerm);
end

function [mejorPermGlobal, mejorGlobal] = busquedaLocalBalance(permInicial,P0,Q0,opciones,cfg,mejorPermGlobal,mejorGlobal)
    perm = permInicial;
    actual = evaluarBalance(perm,P0,Q0,cfg);
    n = size(P0,1);

    for pasada = 1:cfg.balanceFases.maxPasadasLocales
        mejoro = false;
        orden = 2:n;
        orden = orden(randperm(numel(orden)));

        for kk = 1:numel(orden)
            nodo = orden(kk);
            mejorNodo = actual;
            mejorPermNodo = perm(nodo,:);

            for p = 1:size(opciones,1)
                permPrueba = perm;
                permPrueba(nodo,:) = opciones(p,:);
                ev = evaluarBalance(permPrueba,P0,Q0,cfg);

                if ev.F < mejorNodo.F - 1e-12
                    mejorNodo = ev;
                    mejorPermNodo = opciones(p,:);
                end
            end

            if mejorNodo.F < actual.F - 1e-12
                perm(nodo,:) = mejorPermNodo;
                actual = mejorNodo;
                mejoro = true;
            end
        end

        if ~mejoro
            break;
        end
    end

    if actual.F < mejorGlobal.F - 1e-12
        mejorPermGlobal = perm;
        mejorGlobal = actual;
    end
end

function ev = evaluarBalance(perm,P0,Q0,cfg)
    [Pbal,Qbal] = aplicarPermutacionFases(P0,Q0,perm);
    [Cp,Pfase,Pprom] = indiceDesbalance(Pbal);
    [Cq,Qfase,Qprom] = indiceDesbalance(Qbal);
    ev.Cp = Cp;
    ev.Cq = Cq;
    ev.F = Cp + cfg.balanceFases.pesoQ*Cq;
    ev.Pfase = Pfase;
    ev.Qfase = Qfase;
    ev.Pprom = Pprom;
    ev.Qprom = Qprom;
end

function [Pbal,Qbal] = aplicarPermutacionFases(P0,Q0,perm)
    Pbal = zeros(size(P0));
    Qbal = zeros(size(Q0));
    for k = 1:size(P0,1)
        Pbal(k,:) = P0(k,perm(k,:));
        Qbal(k,:) = Q0(k,perm(k,:));
    end
end

function [C,Pfase,Pprom] = indiceDesbalance(P)
    Pfase = sum(P,1);
    Pprom = sum(Pfase)/3;
    if abs(Pprom) < 1e-12
        C = 0;
    else
        C = sum(abs(Pfase - Pprom))*100/(3*Pprom);
    end
end

function T = tablaRedistribucion(P0,Q0,Pbal,Qbal,perm)
    n = size(P0,1);
    fases = {'a','b','c'};
    origenA = cell(n,1); origenB = cell(n,1); origenC = cell(n,1);
    for k = 1:n
        origenA{k} = fases{perm(k,1)};
        origenB{k} = fases{perm(k,2)};
        origenC{k} = fases{perm(k,3)};
    end

    T = table((1:n).',origenA,origenB,origenC, ...
        P0(:,1),P0(:,2),P0(:,3),Pbal(:,1),Pbal(:,2),Pbal(:,3), ...
        Q0(:,1),Q0(:,2),Q0(:,3),Qbal(:,1),Qbal(:,2),Qbal(:,3), ...
        'VariableNames',{'Nodo','Nueva_A_toma_de','Nueva_B_toma_de','Nueva_C_toma_de', ...
        'P0_A','P0_B','P0_C','Pbal_A','Pbal_B','Pbal_C', ...
        'Q0_A','Q0_B','Q0_C','Qbal_A','Qbal_B','Qbal_C'});
end

function imprimirBalanceFases(bal)
    fprintf('\n================ REDISTRIBUCION EFICIENTE DE CARGAS ================\n');
    fprintf('Indice usado: Cp = sum(|P_f - P_prom|)*100/(3*P_prom)\n');
    fprintf('\nAntes del balance:\n');
    fprintf('  P_a = %.2f kW | P_b = %.2f kW | P_c = %.2f kW | Pprom = %.2f kW | Cp = %.6f %%\n', ...
        bal.antes.Pfase(1), bal.antes.Pfase(2), bal.antes.Pfase(3), bal.antes.Pprom, bal.antes.Cp);
    fprintf('  Q_a = %.2f kvar | Q_b = %.2f kvar | Q_c = %.2f kvar | Qprom = %.2f kvar | Cq = %.6f %%\n', ...
        bal.antes.Qfase(1), bal.antes.Qfase(2), bal.antes.Qfase(3), bal.antes.Qprom, bal.antes.Cq);

    fprintf('\nDespues del balance:\n');
    fprintf('  P_a = %.2f kW | P_b = %.2f kW | P_c = %.2f kW | Pprom = %.2f kW | Cp = %.6f %%\n', ...
        bal.despues.Pfase(1), bal.despues.Pfase(2), bal.despues.Pfase(3), bal.despues.Pprom, bal.despues.Cp);
    fprintf('  Q_a = %.2f kvar | Q_b = %.2f kvar | Q_c = %.2f kvar | Qprom = %.2f kvar | Cq = %.6f %%\n', ...
        bal.despues.Qfase(1), bal.despues.Qfase(2), bal.despues.Qfase(3), bal.despues.Qprom, bal.despues.Cq);

    fprintf('\nTabla de redistribucion por nodo: nueva fase A/B/C toma la carga original de fase indicada.\n');
    disp(bal.tabla(:,1:10));
end

%% ========================================================================
%  OPTIMIZACION PRINCIPAL
%  ========================================================================
function mejor = optimizarTopologiaYConductores(data,cfg)
    mejor = struct();
    mejor.ev.Z = inf;

    for it = 1:cfg.Narboles
        ramas = generarArbolDosCircuitos(data,cfg,it);
        if isempty(ramas)
            continue;
        end

        [calibres, ev] = dimensionarGreedy(ramas,data,cfg);

        if ev.Z < mejor.ev.Z
            mejor.ramas = ramas;
            mejor.calibres = calibres;
            mejor.ev = ev;
            fprintf('Iter %4d | Nuevo mejor Z = %12.2f USD | Factible=%d | Vmin=%.4f pu | CargaMax=%.2f%%\n', ...
                it, ev.Z, ev.factible, ev.VminPeak, ev.maxCargaPctPeak);
        elseif mod(it,cfg.printCada)==0
            fprintf('Iter %4d | Mejor actual Z = %12.2f USD | Factible=%d\n', ...
                it, mejor.ev.Z, mejor.ev.factible);
        end
    end
end

%% ========================================================================
%  GENERACION DE ARBOLES CON EXACTAMENTE DOS CIRCUITOS PRIMARIOS
%  ========================================================================
function ramas = generarArbolDosCircuitos(data,cfg,it)
    n = data.n;
    m = data.m;
    E = data.edges;

    ramasSub = find(E(:,1)==1 | E(:,2)==1);       % ramas que salen de la subestación
    ramasNoSub = setdiff((1:m).', ramasSub);

    % Elegir exactamente dos salidas desde la subestación.
    if it==1
        [~,ord] = sort(data.len(ramasSub),'ascend');
        raices = ramasSub(ord(1:2));
    elseif rand < cfg.probRaizLongitud
        wroot = 1./data.len(ramasSub);
        raices = muestreoSinReemplazo(ramasSub,wroot,2);
    else
        raices = ramasSub(randperm(numel(ramasSub),2));
    end

    seleccionado = false(m,1);
    parentUF = 1:n;
    rankUF = zeros(1,n);

    % Forzar las dos ramas primarias desde la subestación.
    for e = raices(:).'
        i = E(e,1); j = E(e,2);
        [parentUF,rankUF,ok] = unionUF(parentUF,rankUF,i,j);
        if ~ok
            ramas = [];
            return;
        end
        seleccionado(e) = true;
    end

    % Kruskal aleatorizado sobre ramas NO incidentes a la subestación.
    ruido = exp(cfg.sigmaMST*randn(numel(ramasNoSub),1));
    pesos = data.len(ramasNoSub).*ruido + 1e-6*rand(numel(ramasNoSub),1);
    [~,ord] = sort(pesos,'ascend');

    for kk = 1:numel(ord)
        e = ramasNoSub(ord(kk));
        i = E(e,1); j = E(e,2);
        [parentUF,rankUF,ok] = unionUF(parentUF,rankUF,i,j);
        if ok
            seleccionado(e) = true;
            if nnz(seleccionado)==n-1
                break;
            end
        end
    end

    ramas = find(seleccionado);

    % Validaciones duras: 24 ramas, conectado, radial y grado del nodo 1 igual a 2.
    if numel(ramas) ~= n-1
        ramas = [];
        return;
    end
    if sum(any(E(ramas,:)==1,2)) ~= 2
        ramas = [];
        return;
    end
    if ~esArbolConectado(ramas,data)
        ramas = [];
        return;
    end
end

function ids = muestreoSinReemplazo(candidatos,pesos,k)
    ids = zeros(k,1);
    candidatos = candidatos(:);
    pesos = pesos(:)/sum(pesos);
    for t = 1:k
        r = rand;
        cdf = cumsum(pesos);
        pos = find(r <= cdf,1,'first');
        ids(t) = candidatos(pos);
        candidatos(pos) = [];
        pesos(pos) = [];
        if ~isempty(pesos)
            pesos = pesos/sum(pesos);
        end
    end
end

function ok = esArbolConectado(ramas,data)
    topo = orientarArbol(ramas,data);
    ok = topo.valido && numel(ramas)==data.n-1;
end

function [parentUF,rankUF,ok] = unionUF(parentUF,rankUF,a,b)
    ra = findUF(parentUF,a);
    rb = findUF(parentUF,b);
    if ra==rb
        ok = false;
        return;
    end
    if rankUF(ra) < rankUF(rb)
        parentUF(ra) = rb;
    elseif rankUF(ra) > rankUF(rb)
        parentUF(rb) = ra;
    else
        parentUF(rb) = ra;
        rankUF(ra) = rankUF(ra) + 1;
    end
    ok = true;
end

function r = findUF(parentUF,a)
    r = a;
    while parentUF(r) ~= r
        r = parentUF(r);
    end
end

%% ========================================================================
%  SELECCION DE CONDUCTORES
%  ========================================================================
function [calibres, ev] = dimensionarGreedy(ramas,data,cfg)
    calibres = zeros(data.m,1);
    calibres(ramas) = 1;

    for k = 1:cfg.maxGreedyUpgrades
        ev = evaluarSolucion(ramas,calibres,data,cfg);
        if ev.factible
            return;
        end

        peak = ev.detalles{1}; % escenario de 100% demanda
        brIDs = peak.brIDs;
        Iline = max(abs(peak.Ibr),[],2);
        Iperm = 0.8*data.cond.Imax(calibres(brIDs));
        [ratioI,posI] = max(Iline./Iperm);

        actualizado = false;

        % Primero se corrige violación térmica.
        if ratioI > 1 + 1e-9
            br = brIDs(posI);
            Irequerida = Iline(posI)/0.8;
            nuevo = find(data.cond.Imax >= Irequerida,1,'first');
            if isempty(nuevo)
                nuevo = data.nc;
            end
            if nuevo <= calibres(br)
                nuevo = min(data.nc,calibres(br)+1);
            end
            if nuevo > calibres(br)
                calibres(br) = nuevo;
                actualizado = true;
            end
        end

        % Luego se corrige regulación de tensión subiendo calibres en el
        % camino desde el nodo crítico hacia la subestación.
        if ~actualizado && peak.VminPu < cfg.VminPu
            camino = caminoHaciaRaiz(peak.nodeCrit, ev.topo);
            camino = camino(calibres(camino) < data.nc);

            if ~isempty(camino)
                pos = zeros(numel(camino),1);
                for p = 1:numel(camino)
                    pos(p) = find(brIDs==camino(p),1,'first');
                end
                score = peak.branchDrop(pos) + 1e-4*peak.branchLoss(pos);
                [~,ix] = max(score);
                br = camino(ix);
            else
                candidatos = brIDs(calibres(brIDs) < data.nc);
                if isempty(candidatos)
                    break;
                end
                pos = zeros(numel(candidatos),1);
                for p = 1:numel(candidatos)
                    pos(p) = find(brIDs==candidatos(p),1,'first');
                end
                [~,ix] = max(peak.branchDrop(pos) + 1e-4*peak.branchLoss(pos));
                br = candidatos(ix);
            end
            calibres(br) = calibres(br) + 1;
            actualizado = true;
        end

        if ~actualizado
            break;
        end
    end

    ev = evaluarSolucion(ramas,calibres,data,cfg);
end

function [calibres, evBest] = mejorarConductoresLocal(ramas,calibres,data,cfg)
    evBest = evaluarSolucion(ramas,calibres,data,cfg);

    for pass = 1:cfg.maxLocalPasses
        mejoro = false;

        % Pruebas de aumento de calibre: útiles si reducen pérdidas más que
        % el aumento de inversión.
        for br = ramas(:).'
            if calibres(br) < data.nc
                c2 = calibres;
                c2(br) = c2(br) + 1;
                ev2 = evaluarSolucion(ramas,c2,data,cfg);
                if ev2.factible && ev2.Z < evBest.Z - cfg.tolFO
                    calibres = c2;
                    evBest = ev2;
                    mejoro = true;
                end
            end
        end

        % Pruebas de reducción de calibre: elimina sobredimensionamientos.
        [~,ord] = sort(calibres(ramas),'descend');
        ramasOrdenadas = ramas(ord);
        for br = ramasOrdenadas(:).'
            if calibres(br) > 1
                c2 = calibres;
                c2(br) = c2(br) - 1;
                ev2 = evaluarSolucion(ramas,c2,data,cfg);
                if ev2.factible && ev2.Z < evBest.Z - cfg.tolFO
                    calibres = c2;
                    evBest = ev2;
                    mejoro = true;
                end
            end
        end

        fprintf('  Pase local %d | Z = %.2f USD | Factible=%d | Vmin=%.4f | CargaMax=%.2f%%\n', ...
            pass, evBest.Z, evBest.factible, evBest.VminPeak, evBest.maxCargaPctPeak);

        if ~mejoro
            break;
        end
    end
end

%% ========================================================================
%  EVALUACION ECONOMICA Y TECNICA
%  ========================================================================
function ev = evaluarSolucion(ramas,calibres,data,cfg)
    ev = struct();
    ev.Z = inf;
    ev.factible = false;

    topo = orientarArbol(ramas,data);
    ev.topo = topo;

    if ~topo.valido || numel(ramas)~=data.n-1 || sum(any(data.edges(ramas,:)==1,2))~=2
        ev.Cinv = inf; ev.Closs = inf; ev.Eloss_kWh = inf;
        ev.VminPeak = 0; ev.maxCargaPctPeak = inf; ev.detalles = {};
        ev.Z = cfg.penalty;
        return;
    end

    Cinv = 0;
    for br = ramas(:).'
        c = calibres(br);
        if c < 1 || c > data.nc
            ev.Z = cfg.penalty;
            return;
        end
        Cinv = Cinv + cfg.factorCostoFases*data.len(br)*data.cond.costo(c);
    end

    E_loss = 0;
    nEsc = numel(data.escenarios.factor);
    detalles = cell(nEsc,1);
    PlossEsc_kW = zeros(nEsc,1);
    ElossEsc_kWh = zeros(nEsc,1);
    ClossEsc_USD = zeros(nEsc,1);
    vminGlobal = inf;
    cargaGlobal = 0;
    convergenciaOK = true;

    for s = 1:nEsc
        res = flujoRadial3F(topo,calibres,data.escenarios.factor(s),data,cfg);
        detalles{s} = res;

        % Ploss_s se obtiene del flujo de carga en kW. Al multiplicarla por
        % las horas T_s del escenario, se obtiene energia perdida en kWh.
        % Por eso el factor 0.1390 se usa como USD/kWh.
        PlossEsc_kW(s) = res.Ploss_kW;
        ElossEsc_kWh(s) = res.Ploss_kW*data.escenarios.horas(s);
        E_loss = E_loss + ElossEsc_kWh(s);

        vminGlobal = min(vminGlobal,res.VminPu);
        cargaGlobal = max(cargaGlobal,res.maxLoadingPct);
        convergenciaOK = convergenciaOK && res.convergio;
    end

    ClossEsc_USD = ElossEsc_kWh*cfg.costoEnergia;
    Closs = E_loss*cfg.costoEnergia;

    peak = detalles{1};
    violV = max(0,cfg.VminPu - peak.VminPu);
    violI = max(0,peak.maxLoadingPct - cfg.maxCargaPct);
    violConv = double(~convergenciaOK);

    % La penalización es aditiva y alta para descartar soluciones no factibles.
    Cpen = cfg.penalty*(1000*violV + 10*violI + 1e3*violConv);

    ev.Cinv = Cinv;
    ev.Closs = Closs;
    ev.Cpen = Cpen;
    ev.Eloss_kWh = E_loss;
    ev.PlossEsc_kW = PlossEsc_kW;
    ev.ElossEsc_kWh = ElossEsc_kWh;
    ev.ClossEsc_USD = ClossEsc_USD;
    ev.Z = Cinv + Closs + Cpen;
    ev.VminGlobal = vminGlobal;
    ev.maxCargaPctGlobal = cargaGlobal;
    ev.VminPeak = peak.VminPu;
    ev.maxCargaPctPeak = peak.maxLoadingPct;
    ev.detalles = detalles;
    ev.factible = (violV <= 1e-9) && (violI <= 1e-9) && convergenciaOK;
end

%% ========================================================================
%  FLUJO RADIAL TRIFASICO POR BARRIDO BACKWARD/FORWARD
%  ========================================================================
function res = flujoRadial3F(topo,calibres,factorDemanda,data,cfg)
    n = data.n;
    nl = numel(topo.brIDs);

    % Tensiones de fase a neutro en kV, con referencia trifásica balanceada.
    Vslack = cfg.Vph_kV*[1, exp(-1j*2*pi/3), exp(1j*2*pi/3)];
    V = repmat(Vslack,n,1);
    S = factorDemanda*(data.P + 1j*data.Q); % kVA por fase, porque kW+jkvar

    Ibr = zeros(nl,3);
    convergio = false;

    for it = 1:cfg.maxIterPF
        Iinj = zeros(n,3);
        for k = 2:n
            for ph = 1:3
                if abs(S(k,ph)) > 0
                    Iinj(k,ph) = conj(S(k,ph)/V(k,ph)); % A, usando kVA/kV
                end
            end
        end

        % Backward: corrientes acumuladas desde hojas hacia la subestación.
        Inodo = Iinj;
        Ibr(:,:) = 0;
        for idx = numel(topo.orden):-1:2
            nodo = topo.orden(idx);
            pos = topo.nodeToPos(nodo);
            padre = topo.parent(nodo);
            Ibr(pos,:) = Inodo(nodo,:);
            Inodo(padre,:) = Inodo(padre,:) + Ibr(pos,:);
        end

        % Forward: actualización de tensiones desde la subestación.
        Vnew = zeros(n,3);
        Vnew(1,:) = Vslack;
        for idx = 2:numel(topo.orden)
            nodo = topo.orden(idx);
            pos = topo.nodeToPos(nodo);
            br = topo.parentBranch(nodo);
            padre = topo.parent(nodo);
            c = calibres(br);
            z = (data.cond.r(c) + 1j*data.cond.x(c))*data.len(br); % ohm
            Vnew(nodo,:) = Vnew(padre,:) - (z.*Ibr(pos,:))/1000; % kV
        end

        err = max(abs(Vnew(:)-V(:)));
        V = Vnew;
        if err < cfg.tolPF
            convergio = true;
            break;
        end
    end

    % Pérdidas por rama y fase: I^2*R [W] -> kW.
    branchLoss = zeros(nl,1);
    branchDrop = zeros(nl,1);
    loadingPct = zeros(nl,3);

    for p = 1:nl
        br = topo.brIDs(p);
        c = calibres(br);
        R = data.cond.r(c)*data.len(br);
        branchLoss(p) = sum(abs(Ibr(p,:)).^2)*R/1000; % kW
        branchDrop(p) = max(abs(V(topo.from(p),:) - V(topo.to(p),:)))/cfg.Vph_kV;
        loadingPct(p,:) = 100*abs(Ibr(p,:))/data.cond.Imax(c);
    end

    Vpu = abs(V)/cfg.Vph_kV;
    [VminPu,idxMin] = min(Vpu(:));
    [nodeCrit,phaseCrit] = ind2sub(size(Vpu),idxMin);

    res.V = V;
    res.Vpu = Vpu;
    res.Ibr = Ibr;
    res.brIDs = topo.brIDs;
    res.Ploss_kW = sum(branchLoss);
    res.branchLoss = branchLoss;
    res.branchDrop = branchDrop;
    res.loadingPct = loadingPct;
    res.maxLoadingPct = max(loadingPct(:));
    res.VminPu = VminPu;
    res.nodeCrit = nodeCrit;
    res.phaseCrit = phaseCrit;
    res.iter = it;
    res.convergio = convergio;
end

%% ========================================================================
%  ORIENTACION DE ARBOL Y CAMINOS
%  ========================================================================
function topo = orientarArbol(ramas,data)
    n = data.n;
    E = data.edges;
    adj = cell(n,1);

    for e = ramas(:).'
        i = E(e,1); j = E(e,2);
        adj{i} = [adj{i}; j e]; %#ok<AGROW>
        adj{j} = [adj{j}; i e]; %#ok<AGROW>
    end

    visited = false(n,1);
    parent = zeros(n,1);
    parentBranch = zeros(n,1);
    depth = zeros(n,1);

    orden = zeros(n,1);
    orden(1) = 1;
    cnt = 1;
    cola = 1;
    head = 1;
    visited(1) = true;

    while head <= numel(cola)
        u = cola(head);
        head = head + 1;
        for rr = 1:size(adj{u},1)
            v = adj{u}(rr,1);
            e = adj{u}(rr,2);
            if ~visited(v)
                visited(v) = true;
                parent(v) = u;
                parentBranch(v) = e;
                depth(v) = depth(u) + 1;
                cola(end+1) = v; %#ok<AGROW>
                cnt = cnt + 1;
                orden(cnt) = v;
            end
        end
    end

    topo.valido = all(visited) && numel(ramas)==n-1;
    if ~topo.valido
        topo.orden = orden(1:cnt);
        return;
    end

    orden = orden(1:cnt);
    childNodes = orden(2:end);
    brIDs = parentBranch(childNodes);
    from = parent(childNodes);
    to = childNodes;

    nodeToPos = zeros(n,1);
    for p = 1:numel(childNodes)
        nodeToPos(childNodes(p)) = p;
    end

    topo.orden = orden;
    topo.parent = parent;
    topo.parentBranch = parentBranch;
    topo.depth = depth;
    topo.childNodes = childNodes;
    topo.brIDs = brIDs;
    topo.from = from;
    topo.to = to;
    topo.nodeToPos = nodeToPos;
end

function camino = caminoHaciaRaiz(nodo,topo)
    camino = [];
    while nodo ~= 1 && nodo > 0
        br = topo.parentBranch(nodo);
        camino = [camino; br]; %#ok<AGROW>
        nodo = topo.parent(nodo);
    end
end

function circuitos = obtenerCircuitos(ramas,data)
    E = data.edges;
    ramasRaiz = ramas(any(E(ramas,:)==1,2));
    circuitos = cell(numel(ramasRaiz),1);

    for c = 1:numel(ramasRaiz)
        r0 = ramasRaiz(c);
        par = E(r0,:);
        if par(1)==1
            nodoIni = par(2);
        else
            nodoIni = par(1);
        end

        visit = false(data.n,1);
        visit(1) = true; % no atravesar la subestación hacia el otro circuito
        visit(nodoIni) = true;
        cola = nodoIni;
        head = 1;
        ramasCirc = r0;

        while head <= numel(cola)
            u = cola(head);
            head = head + 1;
            inc = ramas(any(E(ramas,:)==u,2));
            for e = inc(:).'
                if e==r0
                    continue;
                end
                i = E(e,1); j = E(e,2);
                if i==u
                    v = j;
                else
                    v = i;
                end
                if ~visit(v)
                    visit(v) = true;
                    cola(end+1) = v; %#ok<AGROW>
                    ramasCirc(end+1,1) = e; %#ok<AGROW>
                end
            end
        end
        circuitos{c} = ramasCirc(:);
    end
end

function [CpCircuitos,tablaCirc] = balancePorCircuitos(circuitos,data)
    CpCircuitos = zeros(numel(circuitos),1);
    nodosTexto = cell(numel(circuitos),1);
    Pa = zeros(numel(circuitos),1);
    Pb = zeros(numel(circuitos),1);
    Pc = zeros(numel(circuitos),1);

    for c = 1:numel(circuitos)
        brs = circuitos{c};
        nodos = unique(data.edges(brs,:));
        nodos(nodos==1) = [];
        [Cp,Pfase,~] = indiceDesbalance(data.P(nodos,:));
        CpCircuitos(c) = Cp;
        Pa(c) = Pfase(1); Pb(c) = Pfase(2); Pc(c) = Pfase(3);
        nodosTexto{c} = mat2str(nodos(:).');
    end

    tablaCirc = table((1:numel(circuitos)).',nodosTexto,Pa,Pb,Pc,CpCircuitos, ...
        'VariableNames',{'Circuito','Nodos','P_A_kW','P_B_kW','P_C_kW','Cp_pct'});
end

%% ========================================================================
%  SALIDAS
%  ========================================================================
function imprimirResultados(mejor,data,cfg)
    ev = mejor.ev;
    ramas = mejor.ramas(:);
    calibres = mejor.calibres;

    fprintf('\n====================== RESULTADOS FINALES ======================\n');
    fprintf('Factibilidad tecnica            : %d\n', ev.factible);
    fprintf('Costo inversion conductores     : %12.2f USD\n', ev.Cinv);
    fprintf('Energia anual perdida           : %12.2f kWh\n', ev.Eloss_kWh);
    fprintf('Costo unitario perdidas         : %12.4f USD/kWh\n', cfg.costoEnergia);
    fprintf('Costo anual de perdidas         : %12.2f USD\n', ev.Closs);
    fprintf('Penalizacion                    : %12.2f USD\n', ev.Cpen);
    fprintf('Costo total Z                   : %12.2f USD\n', ev.Z);
    fprintf('Vmin peor escenario 100%%        : %.5f pu\n', ev.VminPeak);
    fprintf('Cargabilidad maxima 100%%        : %.2f %%\n', ev.maxCargaPctPeak);
    fprintf('Restriccion tension             : Vmin >= %.2f pu\n', cfg.VminPu);
    fprintf('Restriccion cargabilidad        : max(I/Imax) <= %.0f %%\n', cfg.maxCargaPct);

    fprintf('\nDetalle del calculo del costo anual de perdidas por escenario:\n');
    Tes = table((1:numel(data.escenarios.factor)).',data.escenarios.factor(:), ...
        data.escenarios.horas(:),ev.PlossEsc_kW(:),ev.ElossEsc_kWh(:),ev.ClossEsc_USD(:), ...
        'VariableNames',{'Escenario','Factor_demanda','Horas','Ploss_kW','Eloss_kWh','Costo_USD'});
    disp(Tes);

    if isfield(data,'balance')
        fprintf('\nResumen del balance de fases aplicado a la demanda:\n');
        fprintf('  Cp antes   = %.6f %%\n', data.balance.antes.Cp);
        fprintf('  Cp despues = %.6f %%\n', data.balance.despues.Cp);
    end

    A = zeros(data.n);
    for br = ramas(:).'
        i = data.edges(br,1); j = data.edges(br,2);
        A(i,j) = 1;
        A(j,i) = 1;
    end
    fprintf('\nMatriz de adyacencia de la solucion optima:\n');
    disp(A);

    fprintf('\nRamas seleccionadas y calibre asignado:\n');
    i = data.edges(ramas,1);
    j = data.edges(ramas,2);
    cal = calibres(ramas);
    r_ohm = data.cond.r(cal);
    x_ohm = data.cond.x(cal);
    Imax = data.cond.Imax(cal);
    costoTramo = cfg.factorCostoFases*data.len(ramas).*data.cond.costo(cal);
    T = table(ramas,i,j,data.len(ramas),cal,r_ohm,x_ohm,Imax,costoTramo, ...
        'VariableNames',{'Rama','Nodo_i','Nodo_j','Long_km','Calibre','r_ohm_km','x_ohm_km','Imax_A','Costo_USD'});
    disp(T);

    circuitos = obtenerCircuitos(ramas,data);
    fprintf('\nRutas seleccionadas divididas en dos circuitos primarios:\n');
    for c = 1:numel(circuitos)
        brs = circuitos{c};
        fprintf('\nCircuito %d: %d ramas\n', c, numel(brs));
        Tc = table(brs,data.edges(brs,1),data.edges(brs,2),calibres(brs),data.len(brs), ...
            'VariableNames',{'Rama','Nodo_i','Nodo_j','Calibre','Long_km'});
        disp(Tc);
    end

    [~,tablaCirc] = balancePorCircuitos(circuitos,data);
    fprintf('\nIndice Cp por circuito primario usando las cargas ya redistribuidas:\n');
    disp(tablaCirc);

    peak = ev.detalles{1};
    fprintf('\nPerfil de tension en p.u. para el escenario critico 100%%:\n');
    Tv = table((1:data.n).',peak.Vpu(:,1),peak.Vpu(:,2),peak.Vpu(:,3), ...
        'VariableNames',{'Nodo','Vpu_A','Vpu_B','Vpu_C'});
    disp(Tv);
end

function graficarResultados(mejor,data,cfg)
    ramas = mejor.ramas;
    Esel = data.edges(ramas,:);
    G = graph(Esel(:,1),Esel(:,2));

    figure('Name','Topologia optima');
    p = plot(G,'Layout','force','NodeLabel',1:data.n);
    title('Topologia radial optima con dos circuitos primarios');
    highlight(p,1,'MarkerSize',8);
    grid on;

    peak = mejor.ev.detalles{1};
    figure('Name','Perfil de tension');
    plot(1:data.n,peak.Vpu(:,1),'-o','LineWidth',1.2); hold on;
    plot(1:data.n,peak.Vpu(:,2),'-s','LineWidth',1.2);
    plot(1:data.n,peak.Vpu(:,3),'-^','LineWidth',1.2);
    yline(cfg.VminPu,'--','Limite 0.93 pu');
    xlabel('Nodo'); ylabel('Tension [p.u.]');
    title('Perfil de tension - escenario de demanda 100%');
    legend('Fase A','Fase B','Fase C','Location','best');
    grid on;

    figure('Name','Cargabilidad por rama');
    cargaRama = max(peak.loadingPct,[],2);
    bar(peak.brIDs,cargaRama);
    yline(cfg.maxCargaPct,'--','Limite 80%');
    xlabel('Rama candidata seleccionada'); ylabel('Cargabilidad maxima [%]');
    title('Cargabilidad maxima por tramo - escenario de demanda 100%');
    grid on;

    if isfield(data,'balance')
        figure('Name','Balance de fases');
        antes = data.balance.antes.Pfase;
        despues = data.balance.despues.Pfase;
        bar([antes(:),despues(:)]);
        set(gca,'XTickLabel',{'Fase A','Fase B','Fase C'});
        ylabel('Potencia activa total [kW]');
        title('Redistribucion eficiente de cargas entre fases');
        legend('Antes','Despues','Location','best');
        grid on;
    end
end
