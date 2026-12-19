def read_VCF(path):
    """
    Читаем файл с данными
    arguments: file= "population.vcf"
    Returns:
    n_group # число образцов (манулов)
    spectrum = {} #словарь альтернативных аллелей
    """
    spectrum = {} #словарь альтернативных аллелей
    n_group=None
    with open(path,'r') as f:
        for row in f:
            """
            Проверяем и пропускаем первую строку
            """
            if row.startswith('##'):
                continue
            if row.startswith("#CHROM"):
                """строка шапки данных;
                считаем число образцов вфайле(длина строки - 9 первых колонок)
                """
                n_group=len(row.strip('\n').split('\t'))-9
                continue
            line=row.strip() # убираем пробелы и "\n"
            if not line: # если line это пустая строка, пропускаем
                continue
                
                #Теперь работаем с непустой строкой
            fields=line.split("\t")
            if n_group is None:
                n_group=len(fields)-9


            total=0 #счётчик альтернативных аллелей    
            for gt in fields[9:]:
                if gt in ("./.", "."):
                    continue
                for a in gt.split("/"):
                    if a == ".":
                        continue
                    if a != "0":
                        total += 1 # ключ для словаря spectum
            spectrum[total] = spectrum.get(total, 0) + 1

    return n_group,spectrum

# вызываем все переменные из функции read_VCF
path="population.vcf"
n_group, spectrum = read_VCF(path)
max_alt = 2 * n_group #умножаем на 2, потому что диплоидный организм и это максимально возможное число альтернативных аллелей

#выводим таблицу с результатами и градиентом
print(f"{'Alt alleles |':>12}{'Variants |':>12}")
print("-" * 26)
for k in range(max_alt + 1):
    print(f"{k:>12}|{spectrum.get(k, 0):>12}|") #если ключ не задан, то вернёт 0
