"""
Script para Geração de Base de Dados Sintética de Nódulos de Tireoide (TCC 2)
Autora: Mariana Silva
Objetivo: Gerar instâncias de nódulos com citologia indeterminada (Bethesda III e IV),
          parametrizadas a partir de diretrizes e literatura científica pública
          (ACR TI-RADS, Sistema Bethesda 2017 e ATA Guidelines)
          para validação de algoritmos de aprendizado não supervisionado (clustering).
"""

import numpy as np
import pandas as pd

def gerar_base_nodulos_sinteticos(n_amostras=200, random_state=42):
    np.random.seed(random_state)
    
    # 1. Identificadores
    ids_pacientes = [f"PAC_{i+1:03d}" for i in range(n_amostras)]
    ids_nodulos = [f"NOD_{i+1:03d}" for i in range(n_amostras)]
    
    # 2. Definição de 3 perfis biológicos latentes para simular a heterogeneidade real
    # - Perfil 1 (Baixo Risco Ultrassonográfico / Predomínio Hiperplásico-Benigno): ~40%
    # - Perfil 2 (Padrão Folicular Intermediário / Bethesda IV dominante): ~35%
    # - Perfil 3 (Alto Risco Ultrassonográfico / Suspeito de Carcinoma Papilífero): ~25%
    proporcoes_perfis = [0.40, 0.35, 0.25]
    perfis = np.random.choice([1, 2, 3], size=n_amostras, p=proporcoes_perfis)
    
    idades = []
    sexos = []
    tamanhos = []
    citologias = []
    conteudos = []
    ecogenicidades = []
    contornos = []
    formatos = []
    halos = []
    fluxos = []
    microcalcificacoes = []
    linfonodos = []
    acr_tirads = []
    cancer_desfecho = []
    diagnosticos = []
    
    for perfil in perfis:
        # Demografia geral (comum na epidemiologia da tireoide: ~85% mulheres)
        sexo = np.random.choice([1, 2], p=[0.85, 0.15])  # 1=Feminino, 2=Masculino
        idade = int(np.clip(np.random.normal(loc=52, scale=12), 22, 82))
        sexos.append(sexo)
        idades.append(idade)
        
        if perfil == 1:
            # === PERFIL 1: Baixo Risco Ultrassonográfico ===
            tamanho = round(np.random.uniform(1.2, 3.8), 1)
            citologia = np.random.choice([3, 4], p=[0.65, 0.35])  # Maioria Bethesda III
            conteudo = np.random.choice([1, 2, 3], p=[0.20, 0.30, 0.50]) # Bastante misto/espongiforme
            ecogenicidade = np.random.choice([1, 2], p=[0.75, 0.25]) # 1=Iso/hiperecogênico, 2=Hipoecoico
            contorno = 1 # Regular
            formato = 1 # Mais largo que alto
            halo = np.random.choice([1, 2, 99], p=[0.70, 0.15, 0.15]) # Halo preservado
            fluxo = np.random.choice([1, 2], p=[0.60, 0.40]) # Avascular ou periférico
            microcalc = 0 # Sem microcalcificações
            linfo = 0 # Linfonodos normais
            tirads = np.random.choice([2, 3, 4], p=[0.20, 0.65, 0.15]) # TR2/TR3 predominante
            
            # Desfecho clínico real (Baixa malignidade: ~8%)
            ca = np.random.choice([0, 1], p=[0.92, 0.08])
            diag = "Bócio Coloide / Nódulo Hiperplásico" if ca == 0 else "Carcinoma Papilífero Variante Folicular"
            
        elif perfil == 2:
            # === PERFIL 2: Suspeita de Padrão Folicular (Bethesda IV predominante) ===
            tamanho = round(np.random.uniform(1.5, 4.5), 1)
            citologia = np.random.choice([3, 4], p=[0.30, 0.70])  # Maioria Bethesda IV
            conteudo = np.random.choice([2, 3], p=[0.85, 0.15]) # Predomínio Sólido
            ecogenicidade = np.random.choice([1, 2], p=[0.45, 0.55]) # Isoecoico ou levemente hipoecoico
            contorno = np.random.choice([1, 2], p=[0.80, 0.20]) # Regular ou levemente ondulado
            formato = 1 # Mais largo que alto
            halo = np.random.choice([1, 2], p=[0.50, 0.50]) # Halo completo ou espessado
            fluxo = np.random.choice([2, 3], p=[0.35, 0.65]) # Fluxo central/intranodular frequente
            microcalc = np.random.choice([0, 1], p=[0.90, 0.10])
            linfo = 0 # Raro acometimento linfonodal em lesões foliculares puras
            tirads = np.random.choice([3, 4], p=[0.40, 0.60]) # TR3/TR4
            
            # Desfecho clínico real (Malignidade intermediária: ~25% a 30%)
            ca = np.random.choice([0, 1], p=[0.72, 0.28])
            if ca == 0:
                diag = "Adenoma Folicular Benigno"
            else:
                diag = np.random.choice(["Carcinoma Folicular", "NIFTP (Neoplasia Folicular Não-Invasiva)"])
                
        else:
            # === PERFIL 3: Alto Risco Ultrassonográfico (Suspeita Clássica de Malignidade) ===
            tamanho = round(np.random.uniform(0.9, 3.2), 1)
            citologia = np.random.choice([3, 4], p=[0.50, 0.50]) # Indeterminado, mas USG muito suspeito
            conteudo = 2 # Sólido
            ecogenicidade = np.random.choice([2, 3], p=[0.60, 0.40]) # 2=Hipoecoico, 3=Muito hipoecoico
            contorno = np.random.choice([2, 3], p=[0.45, 0.55]) # 2=Irregular, 3=Espiculado
            formato = np.random.choice([1, 2], p=[0.40, 0.60]) # Taller-than-wide frequente
            halo = 2 # Ausente
            fluxo = np.random.choice([2, 3], p=[0.40, 0.60]) # Misto / Central
            microcalc = np.random.choice([0, 1], p=[0.25, 0.75]) # Microcalcificações frequentes
            linfo = np.random.choice([0, 1], p=[0.75, 0.25]) # Pode haver linfonodo suspeito
            tirads = np.random.choice([4, 5], p=[0.25, 0.75]) # TR5 predominante
            
            # Desfecho clínico real (Elevada taxa de malignidade: ~70%)
            ca = np.random.choice([0, 1], p=[0.30, 0.70])
            diag = "Carcinoma Papilífero Clássico" if ca == 0 else "Carcinoma Papilífero / Esclerosante"
            if ca == 0:
                diag = "Tireoidite de Hashimoto / Nódulo Hipoecoico Benigno"

        tamanhos.append(tamanho)
        citologias.append(citologia)
        conteudos.append(conteudo)
        ecogenicidades.append(ecogenicidade)
        contornos.append(contorno)
        formatos.append(formato)
        halos.append(halo)
        fluxos.append(fluxo)
        microcalcificacoes.append(microcalc)
        linfonodos.append(linfo)
        acr_tirads.append(tirads)
        cancer_desfecho.append(ca)
        diagnosticos.append(diag)
        
    df = pd.DataFrame({
        # Identificação
        'id_paciente': ids_pacientes,
        'id_nodulo': ids_nodulos,
        
        # Variáveis Clínicas e Demográficas
        'idade': idades,
        'sexo': sexos, # 1=Feminino, 2=Masculino
        
        # Variáveis Citopatológicas
        'citologia': citologias, # 3=Bethesda III, 4=Bethesda IV
        
        # Variáveis Ultrassonográficas Principais
        'usg_tamanho_nodulo_maior': tamanhos, # em cm
        'usg_conteudo_nodulo': conteudos,     # 1=Cístico/Espongiforme, 2=Sólido, 3=Misto
        'usg_ecogenicidade_nodulo': ecogenicidades, # 1=Iso/Hiperecogênico, 2=Hipoecoico, 3=Muito Hipoecoico
        'usg_contorno_nodulo': contornos,     # 1=Regular, 2=Irregular, 3=Espiculado
        'usg_formato': formatos,              # 1=Mais largo que alto, 2=Mais alto que largo
        'usg_halo_nodulo': halos,             # 1=Presente, 2=Ausente/Incompleto, 99=Não descrito
        'usg_fluxo_nodulo': fluxos,           # 1=Ausente/Periférico, 2=Misto, 3=Central predominante
        'usg_microcalcificacoes': microcalcificacoes, # 0=Ausente, 1=Presente
        'usg_linfonodos': linfonodos,         # 0=Normal, 1=Suspeito
        'usg_acr_nodulo': acr_tirads,         # 2=TR2, 3=TR3, 4=TR4, 5=TR5
        
        # Variáveis Externas de Desfecho / Validação (não usadas para gerar os clusters)
        'cancer_de_tireoide': cancer_desfecho, # 0=Benigno, 1=Maligno
        'diagnostico_definitivo': diagnosticos
    })
    
    return df

if __name__ == "__main__":
    import sys
    n_amostras = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    caminho_saida = f"nodulos_sinteticos_{n_amostras}.csv"
    df = gerar_base_nodulos_sinteticos(n_amostras=n_amostras, random_state=42)
    df.to_csv(caminho_saida, sep=";", index=False, encoding="utf-8")
    print(f"-> Base sintética gerada com sucesso: {caminho_saida}")
    print(f"-> Total de nódulos: {len(df)}")
    print(f"-> Distribuição Bethesda: {df['citologia'].value_counts().to_dict()} (3=Bethesda III, 4=Bethesda IV)")
    taxa_ca = df['cancer_de_tireoide'].mean() * 100
    print(f"-> Taxa global de malignidade na validação externa: {taxa_ca:.1f}%")
