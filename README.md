The code of this repository was developed with the support of Claude (Anthropic, Opus model).

# pqsgui

**A desktop app for finding G-quadruplex candidates in human genes with pqsfinder.**

[English](#english) · [Türkçe](#türkçe)

## English

A G-quadruplex (G4) is a four-stranded structure that can form in guanine-rich DNA.
[pqsfinder](https://bioconductor.org/packages/pqsfinder) is an R package that finds sequences which
are likely to form this structure and gives each of them a score. With pqsgui you can use pqsfinder
without writing any R code: you choose your files, set the parameters on the screen and press **Run**.

With pqsgui you can:

- start from a FASTA file, or from a list of gene accession numbers;
- scan many genes, stop the scan and continue it later;
- get the position of every candidate in the genome, and a BED file for genome browsers;
- keep the settings of each run together with its results;
- use the app in English or Turkish, with a light or dark screen.

The candidates are predictions made from the DNA sequence. They do not prove that a G4 forms in the cell.

![The scan screen](docs/scan.png)
*The scan screen: your files at the top, the pqsfinder parameters below them.*

### Installation

1. Download and install [Miniconda](https://www.anaconda.com/download/success).
2. Open **Anaconda Prompt** (Windows) or a terminal (Linux, macOS) and run these three commands:

```
conda env create -f https://raw.githubusercontent.com/e0zturk/pqsgui/main/environment.yml
conda activate pqsgui
pqsgui --setup
```

On a Mac with an Apple processor (M1 or later), run `xcode-select --install` before these commands.

### Starting the app

- **Windows:** double-click the **pqsgui** icon on your desktop. The app opens in its own window.
- **Linux and macOS:** we recommend using the app in your web browser. Double-click the desktop icon,
  or open a terminal and type `conda activate pqsgui` and then `pqsgui`. On some Linux desktops you
  first need to right-click the icon and choose **Allow Launching**. The app has not been tested on macOS yet.

Type `pqsgui --help` to see all options. Your genome files and results are saved in the `pqsgui`
folder in your home folder. To use another folder, run for example `pqsgui --setup --folder D:\pqsgui`.

### Quick start

The `examples` folder contains six genes, so you can try the app without downloading anything.

1. In **FASTA file**, enter `examples/regions.fasta`.
2. In **Regions table**, enter `examples/regions.tsv`.
3. In **Project folder**, enter a new name, for example `proj1`.
4. Press **Run**.

With the default parameters you will get 64 candidates.

![Results of a scan](docs/results.png)
*When the scan is finished, you see the number of candidates for each gene.*

### Using your own gene list

Untick **I have my FASTA file**. The app then prepares the sequences for you with
[acc2region](https://github.com/e0zturk/acc2region).

1. Next to **Genome files**, press **Install**. You only need to do this once. The download is about
   1 GB and takes 4 GB of disk space. If the download is interrupted, press **Continue** and it goes on
   from where it stopped.
2. Next to **Gene list**, press **Prepare**. Choose your list of accession numbers (RefSeq, GenBank,
   Ensembl or UniProt, as .txt, .csv or .tsv) and enter your e-mail address.
3. Press **Find genes**, check the table, and then press **Save as**.

![Gene list window](docs/gene_list.png)
*The gene list window. By default, the files are saved in a new folder named after your list.*

### Results

You will find these files in your project folder:

| File | Content |
|---|---|
| `candidates.tsv` | one row per candidate: gene, position, strand, score and sequence |
| `candidates.bed` | the same candidates, for a genome browser |
| `settings.json`, `run.log`, `task.tsv` | the settings and the record of the run |
| `genes/GENE/` | the files of a single gene, created on the **Split** tab |

In `candidates.tsv`, `start` and `end` are positions within the scanned sequence. `g_start` and
`g_end` are positions on the chromosome.

Keep **overlapping** switched off when you want to count candidates. When it is on, the same region
is listed many times with slightly different ends.

![The Split tab](docs/split.png)
*The Split tab puts the files of each gene into a separate folder.*

### Viewing the candidates in the UCSC Genome Browser

1. Open the [custom tracks page](https://genome.ucsc.edu/cgi-bin/hgCustom) and check that the genome
   is **Human, GRCh38/hg38**. Choose your BED file in the **first** box and press **Submit**.

![Uploading the BED file](docs/ucsc_upload.png)
*Upload the BED file in the first box. The second box is only for descriptions.*

2. Click the link in the **Pos** column to go to the gene.

![List of tracks](docs/ucsc_tracks.png)
*The Items column shows the number of candidates.*

3. To see the names and scores of the candidates, right-click the track and choose **pack**.

![Candidates of ARID2](docs/ucsc_gene.png)
*The black boxes are the candidates of the ARID2 gene, and the arrows show the strand.*

### Citation

If you use the results, please cite pqsfinder:

> Hon J, Martínek T, Zendulka J, Lexa M. pqsfinder: an exhaustive and imperfection-tolerant search
> tool for potential quadruplex-forming sequences in R. *Bioinformatics* 2017;33(21):3373–3379.
> [doi:10.1093/bioinformatics/btx413](https://doi.org/10.1093/bioinformatics/btx413)

### About

pqsgui was planned, directed and tested by Emre Öztürk. It is released under the MIT License.
pqsfinder is a separate package with its own authors and license.

---

## Türkçe

G-dörtlüsü (G4), guanin bakımından zengin DNA bölgelerinde oluşabilen dört zincirli bir yapıdır.
[pqsfinder](https://bioconductor.org/packages/pqsfinder), bu yapıyı oluşturma olasılığı olan dizileri
bulan ve her birine bir puan veren bir R paketidir. pqsgui ile R kodu yazmadan pqsfinder
kullanabilirsiniz. Dosyalarınızı seçip parametreleri ekrandan ayarlamanız ve **Çalıştır** düğmesine
basmanız yeterlidir.

pqsgui ile şunları yapabilirsiniz:

- Taramaya bir FASTA dosyasıyla ya da gen erişim numaralarından oluşan bir listeyle başlayabilirsiniz.
- Çok sayıda geni tarayabilir, taramayı durdurup daha sonra kaldığı yerden sürdürebilirsiniz.
- Her adayın genomdaki yerini ve genom tarayıcılarında açılan BED dosyasını elde edersiniz.
- Her taramada kullandığınız ayarlar sonuçlarla birlikte saklanır.
- Uygulamayı Türkçe ya da İngilizce, açık ya da koyu temayla kullanabilirsiniz.

Bulunan adaylar DNA dizisine göre yapılan tahminlerdir. Hücrede G4 oluştuğunu kanıtlamaz.

![Tarama ekranı](docs/scan_tr.png)
*Tarama ekranı: üstte dosyalarınız, altında pqsfinder parametreleri yer alır.*

### Kurulum

1. [Miniconda](https://www.anaconda.com/download/success) programını indirip kurun.
2. Windows'ta **Anaconda Prompt** uygulamasını, Linux ve macOS'ta terminali açın. Aşağıdaki üç
   komutu sırayla çalıştırın:

```
conda env create -f https://raw.githubusercontent.com/e0zturk/pqsgui/main/environment.yml
conda activate pqsgui
pqsgui --setup
```

Apple işlemcili bir Mac (M1 ve sonrası) kullanıyorsanız, bu komutlardan önce `xcode-select --install`
komutunu çalıştırın.

### Uygulamayı açmak

- **Windows:** Masaüstündeki **pqsgui** simgesine çift tıklayın. Uygulama kendi penceresinde açılır.
- **Linux ve macOS:** Uygulamayı internet tarayıcısında kullanmanızı öneririz. Masaüstü simgesine
  çift tıklayabilir ya da terminale önce `conda activate pqsgui`, sonra `pqsgui` yazabilirsiniz. Bazı
  Linux masaüstlerinde önce simgeye sağ tıklayıp **Başlatmaya İzin Ver** seçeneğini işaretlemeniz
  gerekir. Uygulama macOS üzerinde henüz denenmedi.

Bütün seçenekleri görmek için `pqsgui --help` yazın. Genom dosyalarınız ve sonuçlarınız, kullanıcı
klasörünüzdeki `pqsgui` klasörüne kaydedilir. Başka bir klasör kullanmak isterseniz, örneğin
`pqsgui --setup --folder D:\pqsgui` komutunu çalıştırın.

### İlk deneme

`examples` klasöründe altı gen hazır olarak bulunur. Böylece hiçbir şey indirmeden uygulamayı
deneyebilirsiniz.

1. **FASTA dosyası** kutusuna `examples/regions.fasta` yazın.
2. **Bölge tablosu** kutusuna `examples/regions.tsv` yazın.
3. **Proje klasörü** kutusuna yeni bir ad yazın, örneğin `proj1`.
4. **Çalıştır** düğmesine basın.

Varsayılan parametrelerle 64 aday bulunur.

![Tarama sonuçları](docs/results_tr.png)
*Tarama bitince her gende kaç aday bulunduğunu görürsünüz.*

### Kendi gen listenizi kullanmak

**FASTA dosyam var** işaretini kaldırın. Uygulama dizileri sizin için
[acc2region](https://github.com/e0zturk/acc2region) ile hazırlar.

1. **Genom dosyaları** yazısının yanındaki **Kur** düğmesine basın. Bu işlem yalnızca bir kez yapılır.
   Yaklaşık 1 GB veri indirilir ve diskte 4 GB yer kaplar. İndirme yarıda kalırsa **Devam et**
   düğmesine basın, kaldığı yerden sürer.
2. **Gen listesi** yazısının yanındaki **Hazırla** düğmesine basın. Erişim numaralarınızın listesini
   seçin (RefSeq, GenBank, Ensembl ya da UniProt; .txt, .csv ya da .tsv) ve e-posta adresinizi yazın.
3. **Genleri bul** düğmesine basın, tabloyu kontrol edin ve **Farklı kaydet** düğmesine basın.

![Gen listesi penceresi](docs/gene_list_tr.png)
*Gen listesi penceresi. Dosyalar, aksini seçmezseniz listenizin adını taşıyan yeni bir klasöre kaydedilir.*

### Sonuçlar

Proje klasörünüzde şu dosyaları bulursunuz:

| Dosya | İçerik |
|---|---|
| `candidates.tsv` | her satırda bir aday: gen, yer, zincir, puan ve dizi |
| `candidates.bed` | aynı adaylar, genom tarayıcısı için |
| `settings.json`, `run.log`, `task.tsv` | taramanın ayarları ve kayıtları |
| `genes/GEN/` | tek bir genin dosyaları; **Ayır** sekmesinde oluşturulur |

`candidates.tsv` dosyasındaki `start` ve `end` sütunları adayın taranan dizi içindeki yerini,
`g_start` ve `g_end` sütunları ise kromozom üzerindeki yerini gösterir.

Adayları sayacaksanız **overlapping** seçeneğini kapalı bırakın. Bu seçenek açıkken aynı bölge,
bitişi biraz farklı biçimde birçok kez listelenir.

![Ayır sekmesi](docs/split_tr.png)
*Ayır sekmesi her genin dosyalarını ayrı bir klasöre koyar.*

### Adayları UCSC Genome Browser'da görmek

1. [Custom tracks sayfasını](https://genome.ucsc.edu/cgi-bin/hgCustom) açın ve genomun **Human,
   GRCh38/hg38** olduğunu kontrol edin. BED dosyanızı **birinci** kutuya yükleyip **Submit** düğmesine
   basın.

![BED dosyasını yükleme](docs/ucsc_upload.png)
*BED dosyasını birinci kutuya yükleyin. İkinci kutu yalnızca açıklama metni içindir.*

2. Gene gitmek için **Pos** sütunundaki bağlantıya tıklayın.

![İz listesi](docs/ucsc_tracks.png)
*Items sütunu aday sayısını gösterir.*

3. Adayların adlarını ve puanlarını görmek için ize sağ tıklayıp **pack** seçeneğini seçin.

![ARID2 geninin adayları](docs/ucsc_gene.png)
*Siyah kutular ARID2 geninin adaylarıdır, oklar ise zinciri gösterir.*

### Kaynak gösterme

Sonuçları kullanırsanız lütfen pqsfinder makalesini kaynak gösterin:

> Hon J, Martínek T, Zendulka J, Lexa M. pqsfinder: an exhaustive and imperfection-tolerant search
> tool for potential quadruplex-forming sequences in R. *Bioinformatics* 2017;33(21):3373–3379.
> [doi:10.1093/bioinformatics/btx413](https://doi.org/10.1093/bioinformatics/btx413)

### Hakkında

pqsgui, Emre Öztürk tarafından tasarlanmış, yönlendirilmiş ve sınanmıştır. MIT lisansıyla
yayımlanmaktadır. pqsfinder, kendi yazarları ve lisansı olan ayrı bir pakettir.
