def read_fasta(file):
    """
    Читаем файл с данными
    arguments: file= "hemoglobins.fa"
    Returns:
    order #список названий  для каждой группы ">..."
    """
    order=[] #список названий ">..."
    chunks=[]#список последовательностей
    name=None
    with open("hemoglobins.fa",'r') as f:
        for line in f:
            line=line.strip() #убираем пробелы
            if not line: continue
            if line.startswith('>'):
                if name is not None:
                    order.append((name,"".join(chunks)))
                name=line[1:].strip().split()[0]
                chunks=[]
            else:
                chunks.append(line.upper())
        """Отдельно прописываем вручyую.
         Учитываем последний заголовок и конец файла"""            
        if name is not None:
            order.append((name,"".join(chunks))) 
    return order

positive_charge=set("KRH") #множество для белков с положительным зарядом
negative_charge=set("DE") #множество для белков с отрицательным зарядом

def count_protein(seq):
    """
    Считает количество положительно и отрицательно заряженных белков. Считает суммарный заряд. 
    Вычисляем долю положительно заряженных аминокислот и долю отрицательно заряженных аминокислот
    Принимаем, что 'K'/'R'/'H' равен "+1", 'D'/'E' равен "-1", а все остальные символы будут "0".
    """
    count_pos=0 #счётчик числа аминокислот с положитеьным зарядом
    count_neg=0 #счётчик числа аминокислот с отрицательным зарядом
    count_prot=0 #счётчик числа аминокислот
    for aa in seq:
        if aa in positive_charge:
            count_pos+=1
        elif aa in negative_charge:
            count_neg+=1
        count_prot+=1
    count_ch=count_pos-count_neg #суммарный заряд
    """согласно условию (число K+R+H минус число D+E)"""
    D_pos=count_pos/count_prot #доля положительно заряженных аминоксилот
    D_neg=count_neg/count_prot #доля отрицательно заряженных аминокислот
    return count_ch,D_pos,D_neg

#Вызываем все необходимые нам данные из двух функций и создаём таблицу
order = read_fasta("hemoglobins.fa")
# Шапка таблицы
print(f"{'|имя последовательности |':<22}{'Доля с (+) |':<8}{'Доля с (-) |':<8}{'Суммарный заряд |':<10}")

res={} #сразу в цикле сделаем словарь.Где значение- name; ключ-charge
for name, seq in order:
    charge, fp, fn = count_protein(seq)
    print(f"|{name:<23}|{fp:<11.2f}|{fn:>11.2f}|{charge:>16}|")
    res[name]=charge

best_name=max(res, key=res.get)

print(f"\nНаибольший суммарный заряд: {best_name} ({res[best_name]})")
