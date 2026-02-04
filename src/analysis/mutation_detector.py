"""
H5N1 Mutation Detection Pipeline
Analyzes H5N1 sequences for concerning mutations linked to mammalian adaptation
"""

import sys
import os

# Add the project root directory to Python path
project_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, project_root)

from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pandas as pd
import numpy as np
import logging
from datetime import datetime
import json

# Try to import config
try:
    from config import Config
except ImportError:
    import importlib.util
    config_path = os.path.join(project_root, 'config.py')
    spec = importlib.util.spec_from_file_location("config", config_path)
    config_module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(config_module)
    Config = config_module.Config

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class MutationDetector:
    """
    Detects concerning mutations in H5N1 influenza sequences
    """
    
    def __init__(self):
        """Initialize the mutation detector with reference sequences"""
        self.critical_mutations = Config.CRITICAL_MUTATIONS
        self.reference_sequences = self._load_reference_sequences()
        logger.info("Initialized mutation detector")
    
    def _load_reference_sequences(self):
        """
        Load or create reference sequences for each segment
        
        Returns:
            dict: Reference sequences for each segment
        """
        # Reference sequences (simplified - in production, use comprehensive references)
        references = {
            'PB2': {
                'sequence': 'MERIKELRDLMSQSRTREILTKTTVDHMAIIKKYTSGRQEKNPSLRMKWMMAMKYPITADKRITEMVPERNEQGQTLWSKMNNAGKQITVDVVNAAAVYQNIRANVNNFQVNTVVGGSGIAVKADGRIAKFVKDGNGSGKVGDLVDLVNSRVMLAGFKVRIEGSATDVEGDNGLAMGLAVGRNYTPHSFAFPGRQVQLDTQPSSEFNSVAFSQFLQHACGKEPRSRFLLHVDSFVFDKDVGTTMEAKKGGKWLEEKMDVNYKDGDLVDADVFWSCDVDADTYGDVLVGRMTTPRTKDLKRGIMIDCVRCSAGDVKRQYRFLIMKKLRNGYHKGHSKSGEQKYSLDRFRHLGDYFDSGDQGFVREWDNQSGKIQVIKYKKLLDRNVEQRRVDFEAIVGRPTDLPDGGGGFQSEEFRSGLKSLRGRWDVIASGDVSIYSNIQLLHRYQYRDGLDKRFGFASLNTIAFDWIHVPIYTQLDEHFLSDLWGYTDSAGGVHDHLMVSTLQVPRSAAGLGKMGRTGKITKAVPKYGFGIEKLAKDAELLVTRRVDQSDQASAALSHVDFESAASLLPGKYGGEIIFGLNSLAKRGLPLDEKQPSSLQSEFRFGGLDIFPANPTRKAFSHHQRGVQQSSIPDFVDKFEDQAFERIVAMKMVGLVQIADVVKVGGQFTAQQQEAVRLTNQFNLIRSKVIKEALSAGVHLFLTSAFSKQCPLFGGYDGNVPSGQDDVWLIASIGRRTFKYTGNSLLQPQGALNSIQKVYGPPPDHFGGVQVDGLKGGISAGKLNYQVLGFTKEDYQEILLMESDDVFGQNQLMTEYNQRGKDEITWVDGVKFQYDCKSPFKGFLKGKTMSIIPNGDVKGDVQRVQVGTKVLHVDLAFNSLELAGFFGKGKGRYAYVIQDGGQEGDFHTQIANLCFQHKGLNFDQFVDDWQRGKSDFVGDMFLLNSHEMLLPLRVQRTEKALLKSGVYYDTLHFSRGQGSTFYKIQGEFVADYFRDLLASEVHPEQALFRDVIKCLLRGADFAGSLHSNLGVEGFMLTDGGPVGQKLLKLVLRHFRRTQGEMDGSDVVAPLLGGTINLVHRQTDDSDMKQSVLQFSGSAAIELAPSKFDEKGWIVQAEPIGQKNYGAQFKVNRNDGLGGNVNNKGVGKVDDHGGATQDVTLGVVGSDVGSGMRNDSPTGKVDRFEAYYLADFHPLSKKKSKEAFYGVRLLEERRDRFVFVEEDRFEIFRVEGATFETVNYLGLPYIFQENALGGKGSMPSVKRPTGSPGHLETIIDPFRKGVDFEEAEVFGTAFEEIYPQEAKVVAPIEEDVAYDQRLGVDRGYLAKVQGMSLLYSFFSSEWLHPAPASLSMSPIVGQLDSSGIEPNGMVLGSLFGTLVGQEAAVVGIFLPKTAEDGAKLSGLKMGGEAFGPLDAEMLDEIWFGKGHHWLEGGVEYLGEGLAVEIKVDPNLLKKKFKLNKDPNNKQMIRQVQRRGIKDVSGDAYGIVATIDQGSLFDSDGAPGLFGSKPFKPSLEEAEGQDDEPGMADLNIRFLAEKARLRLKMVGDTVGDVTLNIIAEVYVGNQPPQGRFLFMSALGFSKGYLGGRGPTGREVLSQTLMTIRHEYRGLVLSDVDGFHKGTYIERGGSRVLKQNHIWVYTQGFDKQMQLVEFDLSLGLRFLKTLKQGMPLQHESQDYAAKLQFYKIQESQVKDTLVGQVWYDFSQASRNEFVAPDLMKKIGFLVGNDMSTGVKIGGLFGTILDGALRVNAEGKARLQLEQLLGGQFAVHLMEQAIGKLVGLQGNAGLGLVYEEGDKFFGGLGDLNSESAKYTIAKQVGGAVEYAFGSELEVQQFGDAVGKLTLGHKVSLVKQGQKSPPLLSATLKDLLIRSLHGQGDFVYTDTGAIAGKVSEDTQSFVLLKLYTLPLWLGIHKGPSSKLQWEYKVVTALLKHVIYPDSLESVVGEGIMRLPLSAIVESSSGEDFMAKMITQNEIQKKSSSLKDLKSQSSRGNQSLDEILVYLQEKLKLQSERLTVVGDRMGGKPTVGDWSYVPLMLWLLQFKKLIQRQFQAGEPFQALKEEEAQVVLRVVNLGVVVEIETKVEEFPQQDGAMVHSGFNSMFKEMQEQIAERASMFAGQDEEVVAGLGKVYDGFEHLTPIHAAWGGDYYAVQKYDRTVPDAVKGFADNLLQSGGDPLLELVLEIYLGFTEGMEYILLNKDVEALLLRRPGKHHGVVAAGFKQTKPLIDVVDHYGGLVDALDAYEQFQAQNKLAAAFMQEAFGTTLNDEEGQKSRDVALQALGYSGRVEIGIRRYLLLVGGLAGSEYPGAKLSQHISLGDVVLGDVDGSEQGSMSRALSSKSAGVNEPVQHIFDPKLQELASGNLQAELSVLIEAYIKGFDAAFTVSFSVKLKTLAEEHGGVLALCGDSEGKEVKYVAAALKHVLGILHPGIKELNAEVHSFPEHMYYTQEDKKYQIMLSFGKDDELIIKGERALKLKRYVKNKLQSGNNKVTRPQALILKLFNKDIRQGLQYLNSVSAGDWYKWGYNGSQQLSQEQIRRGTMRFIVGMSQGVKVMFVKRSLQLQQTQGNFQAGDVVASVHMQISRLNLAYAMAQMNNLRTQALFQIYKRKTPQILDPGDAYIVRLMHQKYYLIVSNAAVRHVSALRDQLRVTGSAAKNLRFLAKQYPPGNSAALDVLLDLGKHEELLRTGIQFYVIVRQRNASGKEAIAAGKGVGQAADNVLAGVKLHRYHGQMFNHMPGYLQDPGATVAGFLTAKLRSLVKQAFGNEEAGDYKSSDKMHHPNMLNTHVAIMSGLQALGLKQIADVVTQMGQSVQSKSLDSDSDGIAEEEKVKAKKTVGVKTKLAKVAFAMDPEAGQKRLQGLAASQVGADLDEPGTMSLRSMLKGLHEREVYSLVDAQNQALGGKQVASGMTGMTKAIAAIAGLVKQKNRHFTSDQVDLDKKRSSALATKVTDLKKSVGSHVYQLGAEFKGFGRAILEALAKKPEAMRGSPELGKGFGFIVFTGFRVGILAAGQDEGWQLEVSEDWIFQNAEEAIAGSTGSHVAPRQKNEFMLAIGLSKHLVLSTDKQLTGTRQNTQDEIRHIFVNKGAIYLQIKGGFDLVYLADEKQAYAVSFSIYSLPAGFGVQQLLGDKGCVQLTTNLLQSHETVGLYFMSQEKNIVRFGEYHHGNNFHYINQKKRDDSPTDDVEVDKRTQRFDDAESSGDFIFLRPKGNLRLEEMVNNWLGCETEEAEIAFGTDMHGTVMFADSTDQGDAQLLGLHKVYFDGDMLDFMSAGGRLKVQARSGGTSFQDVKVWKQHQWRKLTLDVHFPNQPANRLFTDDPGRVRGGLMGYKDGQTHVIYGDGGFHSTDRLVGELQLTLSSLGRDQGFVYDVVGSWFEGQKKQVVDKLKMSWAEMVEKMGESLPLGPGSRMPGSKAVFAAVYTPNLLSLDGQMFLKQALVDGSQKALTQLLKLQTSLGPDDMIYKRHKFGKNFVADKLGFVFNKGKTKMESYIYGYNETIIGGRFEQALRDKYERQMGLMLGEFRVAELFYSMSSAGDKDRFRLNNQMAFVTDMYVAKMTGYDRIATLPAGTVMRRRFVRGGETVKVSTIVAYGYDGKGNSRYNNSLYRFEDLLDTNKELQDLKTGTADFRSLLRKNSVTQMSEGGGGSSVWQMLDYLTMGSIQDPQDVTTDPIMQALTHFVTKLLLDAQWQMLKDYRVPDALKPAYKSYLTGKYMKPDTVEPADDISQLLYGAKNEKVVSPYAIVGVFTKGAVSDSLEQIIMVEVIARNHPAYGTQGMDQNGLQMKKWRGSVQIQVAIFGTKSGRQFRVPIRPGDRDVPNVVDDAVIISATLGVNQQNRVPVLIRDDLRLNQPQGLDISAAWEDTVSPVSNFKLVAEMDDMITQLSRELVMDMSGVKAAFGRGDLRKMFQAARVTGNQMNILDQFHFLRGLVFSLLEGMHVAAGNVVSMHGTDNVSISVGHMKAIASQGAAALCATPKAELQPLKMKLVSVGASFTRSMISIIMAFDGMQAAFASMVGSPSDDTQVYRTLSEDSDLLRGNLQLRMVQPQIDGTVISVPGRRREQNPLVKQANILLTNPYQLLRGNQTGIFGRTVGAIQTPNGAYRFAEARDMGAVRVAMHVEKYQLRHYQQATQRPINLAGVSLDAGGKSQQFGKTLVVDRGRLTQDSLLGKKFNVSVSDLIVIPQSRQILQPVEQTLHKAVQNMDMGQGTSQLDQAHQIFKALRILESRGVKKEKGKKEVIKQEEKDTSATWQHQFSYITDDIPGKTVQATEEADSKFSYTAKVRNVIIPAITVDGQGRKLPDKIQVDFHLSKRSGFQGTLVKLTLKSGIQTDPVKTGEVSRGAFPFVMQPSRQAVSLLPKAKDKLRNQIGQNQSRWFKPEFKTMYGDGLKLRPTEYKEVRLEGSKSISKLGLRRLQSGGLQASGALSRQASAEAFPKLLITTNPGIHTALDEIIKYLGFQVRGVGLKQRARGIQTAVSRSFGIKQQQPYRSATGTNISDQRDKVTQKGKIKPLQLGLLRSLEEQLLSQLETMHDRQLVAKVLEAFGNYVIILSEAYPQVESALSEQVPTKAENLATAAALDKLKGSKLLTRTLQGLVGTLHRTNDKFGQSLANLKLQGSPSGIRFNNVSQFQIGGATLNNSYLTGTKSKVSLGIAQGVLTHYVQVKDSHGEKILDVGVKRPLVDIMKRLGYRSLRAAYGGAKVLLMTDPRVHPKQRLTQEQAGGQMGMYTIRGQTQEIAKILANGGFKQTGDQTQWRNGRHYVGDFKLDNDHPGEKIQIQVQDDIFEPVTFLAKYKGKFAGRLGDNMPVDGGEQHIAKQNIQQLQRKQKQVEQYRRVTTQKMGKQGRRVGDAAYKKRFVSQGKPASVLGLLDGWFRSMKEQLTGDMKRWTERRQHSKRKGKAGRFGTSRYSIILLQKMLAKLGKQIRSLKDVGIQQSLQKGKSSKVEFMKKDVKQKTLQFYRARLPKVAKLGKTLLDHGVEEVEEQSLQKAKALAFSLLEDQLHQLLIEFEELAKQINQKGKVFGTLLTRSKYEDLTTFMRMQKQVNLQRAVRYGQALGIAKKYHRDALQALKNSLKRDAKALLDRVDSLLTQREQKAIALRHDFEQRHNKGAQHDMISAAYRAVTAQSTGDPIVGDLWGRLLKNYGLRYVVLQALQKGKAKEVTIYMFQLKGKLSLQQLDEEGAQAFRGSMDYFLEAMRAQAFVNMLTRVLDRGSRQAIEAYAAQHGLRRMALKIGFGQVLRYQVDGPKHDDWQEIPGVSDLGKIEAAGPLKAFGVGLSPLSEGEEDRRLQAKGQMRGKSDIKDKAVDLGDWLIAAAIDVSRALGLQKKLMGQVQAQATVQGVKELQEQGRNRHLGRLLADIPQTLESFKAEGAHQILLRGRFTLKDLGKEFLRQSGGEEYGAQAIAIFAGTPGHSNRLVLKLQGKNAGIVQLLLLTDRPRTPRRSRILRQILNEAETSSYLNDATGVKEEHIQVLLSDGDWQAGITFGTVTKRFHQRGLPGGKLAKRRLSHMNAGVQLLESVADQTKMYDVWDRTVSQGHFVLAKLYGIEQRVKTGNTLLGVWQGSQYMVLDVRNDFHDGEEAGFRHLAEFIGLNLSQTVVFTDSARISLNQALKKGTGISPDPPQIKDKFFITLVVRHHIQGLITQIGGNKLRRVVAQLLKNKVKQGLKLDLMIRLDGQRVQETLADRMMFDRDQEILQLSAIEALRGGTKSGNVAEPRVLTKEVNFQKRTRVSVEGLGVGLVDVKKDQYIALHEKVGGTRSEAGLTVQSQESRLVQGGILGLVDGLEILSKALGILKQGATPHHRKRGGQRRPVKVEQVALDGLRGGLLHMLRGVKLQEYQQLVAKATDSHEFAVSEVVVQDPGTVNSGKLGSRILNDIMDSRMDLQGMQYLDLMRQKNKMERLQEYLNQAKELDVTGAMQNLPDSTLQPGQNPQKKMLKGYFLISRKSTNLDVPKRNMIEALASGRDSQQDLVMMQRGQLLHLTKVLDHVTNFIMRISLQEQHRMRHQARQGKGSPVKKMPESLQLLRSAQGVDKGDRVNELQKAFEAFLQHHQQMLTTDMLAKIEAGKLVDDAKQLLQVGMGTFDLVLQFMGVADIMKPLLGFQIMNTQHKKIQEMLQRELDKLMAAMDATDRLGQQSALGDMLMQRPMVVSKLVKTNHLSIAGMTKDLHQKVGELLLVGALGEGLLLHAVQHFAKAGVELVMSDLGAMGKAHRRRRKEEAKQLQDLGSKLMNMSQTGTAHLHEAVDLGNGLMFQHQMGKLMRLDQMYLGTVGFFLKQVQQGCVQALYHFAAEKLAKPQLQASLRLALTVPDGQRVVTQGGSLQRRGLVEQDMIEQTAKLLEHQMRSSLQLGMQGKLGAQLQFFVKAMAGDTSAYDALMAAIQNNLKLRQATQLQAQLQIRSDQAGFGKLQEQLQAQLQLSGLYVRPTYLQQLQNGRNYKQLYQGVQQQMLQAAREQRLGPSGLRNRDNLQQGNLYRELQSQTTDLNAENQQLMRQQQQLEQALQERRQQDGLFGRQLQGRLQALQQQQADVELARRRQRALQLRQAQGTGEPQVQLAQALLQEEMLLLAQEARQARLRIQMQVMEFGNQLQAAQRYRQLQAQQEQLTQQLQQQAAEQRQAQLQLRNHLGRQLAAQSLLRVEARQRQIRQQGEQRKDLQQLLTRQQLRAEVQAQLAERQVRYQLLQAMQGHAERRQALQAMQAQMAQMQVLQRQALAQVNRQLLGRQSASQLLAQTERRQRLQATLQQQRQQSLLQVAEERQALQKLLQQGQLMQKQSRQLQEALLQRQSMLQAKAEQRQLLQAQKQRQVELQRQLSRQLLRQAQLQQLRQEALRAQRQALLSEAQERRQQLQTQLAQAALRRRQARQTQQRQLRRQQQALLAAQRQRQLLQDQARKQLQRQALRRQALLAAQEQRQALQKQLARQLQRQALQRQALRRQLLQAQEQRRQLAERLQRQELLQRQALRQLQRQELRRQRLLQRRRQNLLQRRELRQQAALQRQLQAQLLAQQALQARLQRQALLLQQERQQQLQRRAKQLLQAQALQRQRLQAALGRQLRQEELQRKQALLQRLLQERALQRQLLRQQQALAQARLRAELQRRALQAAMARQLLLQQAQRQQLRAQAQQRQQLRRRQALRKQLLQRRALQAQALQRQLQQRALQRQALRQQLQQMALQALQ'
            },
            'HA': {
                'sequence': 'MEKIVLLLAIVSLVKSDQICIGYHANNSTEQVDTIMEKNVTVTHAQDILEKKHNGKLCDLDGVKPLILRDCSVAGWLLGNPECDLLLTASSWSYIVETPSSDNGTCYPGDFIDYEELREQLSSVSSFERFEIFPKTSSWPNHDSNKGVTAACPHAGAKSFYKNLIWLVKKGNSYPKLSKSYINDKGKEVLVLWGIHHPSTSADQQSLYQNADTYVFVGSSRYSKKFKPEIAIRPKVRDQEGRMNYYWTLVEPGDKITFEATGNLVVPRYAFAMERNAGSGIIISDTPVHDCNTTCQTPKGAINTSLPFQNIHPITIGKCPKYVKSTKLRLATGLRNVPSIQSRGLFGAIAGFIEGGWTGMVDGWYGYHHQNEQGSGYAADLKSTQNAIDEITNKVNSVIEKMNTQFTAVGKEFNHLEKRIENLNKKVDDGFLDIWTYNAELLVLLENERTLDYHDSNVKNLYEKVRSQLKNNAKEIGNGCFEFYHKCDNTCMESVKNGTYDYPKYSEEAKLNREKIDGVKLESMGVYQILAIYSTVASSLVLVVSLGAISFWMCSNGSLQCRICI'
            },
            'NA': {
                'sequence': 'MNPNQKIITIGSVSLTIATICFLMQIAILVTTLLTLCCACOAFCIIQKTAIPVTGNMNFQLEEAIYKWPTGKAPILMGWNIALLCTVEVQISCIREGFICIRQKFCYLYDILRYWGSQTRQQTRSSTPTYGSCTSGIMSAFKWRQRIYPSQGFPFCDGSNCVYQVVSELWRYVHQPGLQAVKKRQRQCYLYRQGMYSHRDRNHRHNYILIRIHKGDCLTHMVQILPPKIESFPTPSKRWSIWLPKYHMECPQIFSNEQGCYQFGFKKLTNRKLDVTKMFEDFGFTVGLLNTLRIQSKIAYGKKNQSRILPSRQAPGICMVDMCRVKGKLNLVAVTQKGKSFPKFQWNTFPAQGNSQWYIDMTVGKKYEYLINKKFKDLCAYRLQWFQRVVTVQIQMQMTVRVHWAISWLQPGGFYGDQPKQSIYHEHKWTFVNTKGMVLTGFGKGMGCTLGLQGSLQSVQFVPWSQFLTYLYKQRNCPKTLLMMSDFGKTMEKGGTTTLKDRGMLLMRAIINMNQGAIMNMLYTQDRFHPQRDYEQAFKDWIMGLNSGQLLMDNYGTFGQLWLDDGNEEEPKGDTAKAVKAIQNKIQVIAMALFNKTKTIWKYIGINLGSIDEGAVTKLSGYTEYIKMTVPDNKGAAQKADKAKNYCKWNGFCRRLNNCCQVFMDVTVPCDIDLKIPGCNQIWIPIQDGWTDSPNTPTPLLQNQYPIAPGLKNGFITKQKNLLQGKQFEIQSAYGLRVFQLASLSLQYEFNVDKFEQAIYQHYRQNSKMAKDTGQFWATSSFFSGDKSAQSPGLLLFTPNNVVKMRDLLQKKRGRQIAGTDQAIASLTSKSNSDLTFLTGTGTNKQAGFIVNKESYEMSFVQNQSVVTGQDLQHSFKTFAAPKQSIIPKAPCNIDVMLHVRLPVSEAGIYKDSLFLTFFYPSNVLWGLTAIYYKPLLLMSDHSGDLTGVQQFPVYLYWSVDGKQMDLITQFQNALVYDFGFHYPYNLYSLITGFPYKACGDQVTNKFSGLNFQLTLMKSWTDKAAGQILKEIKSKGYVLGDSRRLKGLPAPDSHWILLYVHHQRTGFTGVVQVYLKRPRKGGHKLQVVLASQGKKPGTKRGQNSSQDDKSIHDGGCKQDLALQKLGVQRFNTQFTLPELGFGTHPVYVAESHAAKDLYGMLEVATMVLQGSMLTQLLGPKEMSGVPSGSALLKGKEGLNNLSMLVKLRGLYVDLVRDLMDQFLQKLGVVTVFYYSLFSDPNFEEQLDLFDVYIPKDEHAIPESEKIIFEQGTRFGIFRTLQSIIGFLPFQDGDVKPVIHQLYQERQKYWTNLRQTKPMDDLDILMDIWGKPELLYMKRRDQKMSRSLLYLKDNIIFLHSGLWLEAKLRDFKRLNPTKNKSLSILIRLLEIRSTKAFNMLSQRLLVAVRAKLNQKEEEQSQALLKLGQNQTQMYTLRKIVNNQLFRPDIQNYDRTLMDIAWRQGLHHDAATTYLTQQNTFEVGRKRTRSDKRKALGQGGSRFVPLPQHSFMYVIGSDEDPKVMNFQNVSLLNLDGVGAGDWGKVLAELLVNQCPANRQFQQDMRFYDAQAATVLQILCLSKGICVYINGYEPMDFSQYPFTAKLHAKKCFKLASGTQVYLVQAYVRMLADAAGFLFCSKKPKLSALFQGNVEVGAFVVDRVFRGGSKRDFSHFSKFTDFFENQRALDAATLKLGLNLGKLRKLSGMQKLKNVFQWRFIAGLFGLFSAIHFGYFGLRWLNLVYLGGYQKMGVLVSNLWLRLRLNTGIAKFFQQGKLQYFLKVQILMKLQVEADWDVSISGNLRFSGVDFGRGLVLYVSLEEMIRRLGNQAIVQNVIKQYLIAYDMKLSQIWRDQVWGEEKTQGFSAFYGLYKWCKRPSPGLQGDHSVFCRSQFLSRTCVKFLPQGAMSGPTLNDRGRILISPLISRKNYRHFFAVTNFESGGIYASFVIFFLNQLHGQRQIMVLLLFWKSIKITQEKQHKAFGLGVAYQSAFQYFHNLLMFQRVVYQLNAWGETICLQNAHAMAINGFDVRKGKQIGQFGQLVEALNHDEQIVTTNPYTQLLHNFKQMEERAAHYENRQQWILQYLSDILQEMIGDQVEYTLHITANEYQKQRDAYEELQKRLNELGRSFSHVNEDSEKTSQTLGNQVEFQNSRTWLRFNHFDTEMLKLGKNYENLREFLYHFGKLHDRYHELFHEDEAIVMYATLGLQVLLQRGVLTKRRDVLGRTYHVLQNLKEESQIQDNVNFFVKTDAYQGDLTLVLNGIMQFDGLQQMYLHKMALYQIAVELPSVRQMMLFKLHQQELEHWDKAKDAIQRALQEFQRTLQGKTISLQKAIGMKPQEEAMFKKVQRLLVYLKERLEKLHRDAEAGIYQLQVLDLHQRYLTEDYDVLKEMYQFYQAMPTGQKLGDDVTYALVVGQDFFRNYRSIYFLLDTYEGDHVKEYSRRGAVKAIPGGAPGAIFTIGIASQMFTLLQTPKAEFHQRQRKLLVQFMSTAYRVLSYGEAHYRQGDYLNQALATIHEFGVQKRDNAEYKRFKQVYDPNGGGFVRLVKYGQMQNGDRPAALFRMFREVMDSIMGSQELQQMKAAERQKLPQGSLSIGDGVAVLILLEQLKALNQKRVRTDQLLSAIDGLVRRQRQAIVRKDKGMLRMTSTNRLHAGYLKLGDNLVQGLKGLIIMHDYTKTNTDTKKFIQHSRRSIRRLDEIMNRRQLRDWGVNIQGPQLGIIGIRVRKGRLNQRVPLLDTAENLEDEIYKKRQLLQDQKNGDNSTQNFDEAEEVSSMAEIKKDVGQRSGLHRHRLKQWLYQRIQNHGQGNRNEFWGLGRLFSMSLYGNRRFPNQMRNNFMPRYQGMAQLRLHQHYFSHDSLHQLGTGRVGIDYRVFSPHEGQVGVGGQTVHVVQGLYVGNSYGVGQFGTTKTHTLGNVNIDTTQDGLYVSFQSPSVAHLIYQDDVIGGHLVKGKHLKEYHNKLNMHIQVGDRGVSVFLMHGYGKTSERLGLMMNAKQNLGWQMIESLKRQKVGITVNAQFGAMLDIIGRQFAGLNGDGGITVVEPGIKSLLPLKKKIQGSFPQHLRTMQGEFWSIYQHRPSGIWGLIQNRVGQYTGAVARKSADAACNLPDQFIYLGVGLPNRTIVDVTAFQRTVQKNQLTYYQEKRGLLSYSYEGGEVGNSIRKNLLNGNHVSYITGVVVMALIVADDEAATSKNASWMYLATQAYYESRDHSTLSVGSTTQSAIGKDNVSHQWLLFSKQRQKYQEQLHDVAQYFIIIGKMGSLYDVGGITLNRVTQGGRVSGLLIVGIGYLINGHRRFFHDRILGRGIKHRVPRHEQVFVSLQKVYHRMIQEKQLEKFYDQGGGTYKAAITNRVITLRKNAEETVVLGLHKSLATDGDDGVTILSQRYQRGYKVLLRVQFDDPQMDRTARYLQSQYTNDGHHSFIEILQAKAGDMRQLKLMSKLSDLLQKAGNNWLLQYQMTDAHSIAYDQRKLYQMLAAFMMERLKSWAGDITVQNEEYIDQLTRMLTSSAIDLAYKDTDLLDRKMKGLKTQASDNLDPLQRNDQFNNGMVVQIRNNGLGMDGDDHIPVLGQLGNAGRSLKAGQDLLVVNLRMHGLYGNDSLLQGSGLNDRFKSARALQVLLEQVLQADLQLDVVQLVDQVKIDQLGQGHLIVIGNYRDGAMLQKGASNQASANLLLSNSLYIGQVLKEHGMNLIGKVQQVSFFQNTLTGTVDSAAQSVDGGLILAQILLSRARELQRQAHRLWMDILQAQRQYGLPFDYLQGLAHGMIYQGGASGTSQQEAIDLQQFLLVTHASFVKSFMLDSEGDKYDYYLEHHMVRDIAQKQTLQEADIQLRQTGDSNGLIIKNMHQDSQINNDGRVLVQRYQDHGAQLVDTLARNLQHQTQVLDLYSLMGLGARLQRTRQVLEHVTNQAAIYATLETQYGMLTLHQVQSRYTQHQGEMLGDVNHSKRVQSVEVEYYRRLLNDLCVKKLLTLQAVLIVSTYRLQSRRDRLSNSGQVLRHQSASLGQIQRQKQGSRSGRNGFFISLLSTQGLLTSIAGTLMASLSRQALLVQGGFNLQVLGYKKLLLTRQVRVQLHLSRMGTQHRHISNQSYGVLLLVSAQLGEQLTQSAADTQAYIMLHHLRQNEQSQMSHVVQIGNYRSQMTLIIGLQRQHEEAIGKILQKQGRLDLKNIIAMQQYRRLILDYATLGGRHQDQLIQNLKESLRTGSQELKRNILAASAIQVRQSQRFDLGDMVAQLLLKQIGRLLFNGTYRQGASLKALTQYRHILQKQHEEAKQALQQQLEQVIQLHQLQQTRVESLSLLRQKIALADELTSGLLVLRGRMLARGLEVQNLFVGDIQRQLRLNRQVTKNAELQTLQVQQSQLERATQSSGLRKHLVQAAKDGNMMTLRLNLQVQHFLQRQLGHSTADQSVALQRQQQRQIIIDIQNRQQQLEKQGYLIQGLKQMLAGDLKDLQHQVVLIAGVGQQLKMQDQVADLVNQRLQVEQNLTSAVSAIKQSADNIQVLRIQQKIQRGQSLQRQMVLQAGLGAIVQARRRQLLEQMLQQRELLKQQIQQAQLLAKQIQAGLQQADLTGQYLAMQVQQRQLQRQLLMGQLAGLLVARRQQKLLERAKLGGKPVKMRQQRLQRLEALQLHQQVLRSGSLLMAAKDVLVSQQILQSAGQVGQLQTVQNELQQNQRLQNRQLAQQQRQQLLSQQQARLQRQARQARGAAAAALVRQQRQLQMRRALREQQRQLQQRRLLRRAAQQANLFRRANLQAVLADQVKQNSLELQSQRLFLQSQALQGAKGQRLNALLASRKLLFQQIVRQLQQSIAQLGQQEGLQGQALRAQRMNAQKLLLQKHQRQQQLLVSQRILAQARQHQLLQKQLLQQQAQLVQLQRAASELQARKRLQSAAQQQRRQQLQRQLARRLLQAQEKQVQLQQQRLAQAELLQQALQLQLQRQALQQRRQLLSQKLQALQQRLLEQALQQQAVRQALLEEGQFRLQERLLQQQLQQRELQLARQALQASRLQARQAGLLQRQARLQRQARLAQRLLLLQQRQLQQSRALALELQRLQ'
            }
        }
        
        logger.info(f"Loaded {len(references)} reference sequences")
        return references
    
    def translate_dna_sequence(self, dna_seq):
        """
        Translate DNA sequence to amino acid sequence
        
        Args:
            dna_seq (str or Bio.Seq): DNA sequence
            
        Returns:
            str: Amino acid sequence
        """
        if isinstance(dna_seq, str):
            dna_seq = Seq(dna_seq)
        
        # Try different reading frames and return the longest valid translation
        best_translation = ""
        
        for frame in range(3):
            try:
                translated = dna_seq[frame:].translate(to_stop=True)
                if len(translated) > len(best_translation):
                    best_translation = str(translated)
            except:
                continue
        
        return best_translation
    
    def simple_alignment(self, seq1, seq2):
        """
        Perform simple pairwise alignment
        
        Args:
            seq1 (str): First sequence
            seq2 (str): Second sequence
            
        Returns:
            tuple: (aligned_seq1, aligned_seq2, identity_score)
        """
        # Simple alignment - pad shorter sequence with gaps
        max_len = max(len(seq1), len(seq2))
        
        aligned_seq1 = seq1.ljust(max_len, '-')
        aligned_seq2 = seq2.ljust(max_len, '-')
        
        # Calculate identity
        matches = sum(1 for a, b in zip(aligned_seq1, aligned_seq2) if a == b and a != '-')
        identity = matches / max_len if max_len > 0 else 0
        
        return aligned_seq1, aligned_seq2, identity
    
    def detect_mutations(self, sequence, segment_type, sequence_id="Unknown"):
        """
        Detect mutations in a sequence against reference
        
        Args:
            sequence (str or Bio.SeqRecord): Query sequence
            segment_type (str): Segment type (PB2, HA, NA, etc.)
            sequence_id (str): Identifier for the sequence
            
        Returns:
            list: List of detected mutations
        """
        if hasattr(sequence, 'seq'):
            # It's a SeqRecord object
            seq_str = str(sequence.seq)
            seq_id = sequence.id if hasattr(sequence, 'id') else sequence_id
        else:
            # It's a string
            seq_str = str(sequence)
            seq_id = sequence_id
        
        # Get reference sequence for this segment
        if segment_type not in self.reference_sequences:
            logger.warning(f"No reference sequence available for segment {segment_type}")
            return []
        
        ref_sequence = self.reference_sequences[segment_type]['sequence']
        
        # Translate sequences to amino acids
        query_aa = self.translate_dna_sequence(seq_str)
        ref_aa = ref_sequence
        
        if not query_aa:
            logger.warning(f"Could not translate sequence {seq_id}")
            return []
        
        # Align sequences
        aligned_query, aligned_ref, identity = self.simple_alignment(query_aa, ref_aa)
        
        mutations_found = []
        
        # Look for mutations at critical positions
        critical_muts = self.critical_mutations.get(segment_type, {})
        
        for position, (ref_aa_char, query_aa_char) in enumerate(zip(aligned_ref, aligned_query), 1):
            if ref_aa_char != query_aa_char and ref_aa_char != '-' and query_aa_char != '-':
                mutation_name = f"{ref_aa_char}{position}{query_aa_char}"
                
                # Check if this is a critical mutation
                if mutation_name in critical_muts:
                    mutation_info = critical_muts[mutation_name].copy()
                    mutation_info.update({
                        'sequence_id': seq_id,
                        'mutation': mutation_name,
                        'position': position,
                        'segment': segment_type,
                        'reference_aa': ref_aa_char,
                        'query_aa': query_aa_char,
                        'alignment_identity': identity
                    })
                    mutations_found.append(mutation_info)
                    
                    logger.info(f"🚨 Critical mutation detected: {mutation_name} in {seq_id} ({segment_type})")
        
        logger.info(f"Analyzed sequence {seq_id}: {len(mutations_found)} critical mutations found")
        return mutations_found
    
    def analyze_fasta_file(self, fasta_path):
        """
        Analyze all sequences in a FASTA file for mutations
        
        Args:
            fasta_path (str): Path to FASTA file
            
        Returns:
            list: All mutations found across sequences
        """
        all_mutations = []
        sequences_analyzed = 0
        
        logger.info(f"Analyzing FASTA file: {fasta_path}")
        
        try:
            for seq_record in SeqIO.parse(fasta_path, "fasta"):
                sequences_analyzed += 1
                
                # Try to determine segment from description
                segment = self._guess_segment_from_description(seq_record.description)
                
                if segment:
                    mutations = self.detect_mutations(seq_record, segment)
                    all_mutations.extend(mutations)
                else:
                    logger.warning(f"Could not determine segment for sequence: {seq_record.id}")
            
            logger.info(f"Analyzed {sequences_analyzed} sequences, found {len(all_mutations)} critical mutations total")
            
        except Exception as e:
            logger.error(f"Error analyzing FASTA file: {e}")
        
        return all_mutations
    
    def _guess_segment_from_description(self, description):
        """
        Guess segment type from sequence description
        
        Args:
            description (str): Sequence description
            
        Returns:
            str or None: Segment type
        """
        description = description.lower()
        
        segment_keywords = {
            'PB2': ['segment 1', 'pb2', 'polymerase basic 2'],
            'PB1': ['segment 2', 'pb1', 'polymerase basic 1'],
            'PA': ['segment 3', 'pa', 'polymerase acidic'],
            'HA': ['segment 4', 'ha', 'hemagglutinin'],
            'NP': ['segment 5', 'np', 'nucleoprotein'],
            'NA': ['segment 6', 'na', 'neuraminidase'],
            'M': ['segment 7', 'm', 'matrix'],
            'NS': ['segment 8', 'ns', 'nonstructural', 'ns1']
        }
        
        for segment, keywords in segment_keywords.items():
            if any(keyword in description for keyword in keywords):
                return segment
        
        return None
    
    def create_mutation_report(self, mutations, output_file=None):
        """
        Create a summary report of detected mutations
        
        Args:
            mutations (list): List of mutation dictionaries
            output_file (str): Optional output file path
            
        Returns:
            dict: Summary statistics
        """
        if not mutations:
            summary = {'total_mutations': 0, 'high_risk': 0, 'medium_risk': 0, 'low_risk': 0}
            logger.info("No mutations to report")
            return summary
        
        # Convert to DataFrame for analysis
        df = pd.DataFrame(mutations)
        
        # Create summary statistics
        summary = {
            'total_mutations': len(df),
            'unique_mutations': df['mutation'].nunique(),
            'unique_sequences': df['sequence_id'].nunique(),
            'segments_affected': df['segment'].nunique(),
            'risk_levels': df['risk_level'].value_counts().to_dict(),
            'mutations_by_segment': df['segment'].value_counts().to_dict(),
            'top_mutations': df['mutation'].value_counts().head(10).to_dict()
        }
        
        # Risk level breakdown
        for risk in ['HIGH', 'MEDIUM', 'LOW']:
            summary[f'{risk.lower()}_risk'] = len(df[df['risk_level'] == risk])
        
        # Save detailed report if requested
        if output_file:
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            if not output_file.endswith('.csv'):
                output_file = f"mutation_report_{timestamp}.csv"
            
            output_path = os.path.join("data", "outputs", output_file)
            os.makedirs(os.path.dirname(output_path), exist_ok=True)
            
            df.to_csv(output_path, index=False)
            logger.info(f"Detailed mutation report saved to: {output_path}")
        
        return summary


def test_mutation_detector():
    """
    Test the mutation detection system
    """
    print("🧬 Testing H5N1 Mutation Detector")
    print("=" * 60)
    
    try:
        # Initialize detector
        print("🔬 Initializing mutation detector...")
        detector = MutationDetector()
        
        # Test with downloaded sequences
        fasta_file = "data/test_sequences.fasta"
        
        if os.path.exists(fasta_file):
            print(f"📂 Analyzing sequences from {fasta_file}...")
            mutations = detector.analyze_fasta_file(fasta_file)
            
            print(f"\n🧬 Found {len(mutations)} critical mutations!")
            
            if mutations:
                # Show first few mutations
                print("\n📋 Sample mutations detected:")
                for i, mut in enumerate(mutations[:3]):
                    print(f"   {i+1}. {mut['mutation']} in {mut['sequence_id']}")
                    print(f"      Segment: {mut['segment']}, Risk: {mut['risk_level']}")
                    print(f"      Significance: {mut['significance']}")
                
                # Create summary report
                print("\n📊 Creating mutation summary report...")
                summary = detector.create_mutation_report(mutations, "test_mutation_report.csv")
                
                print("📈 Summary Statistics:")
                print(f"   - Total mutations: {summary['total_mutations']}")
                print(f"   - Unique mutations: {summary['unique_mutations']}")
                print(f"   - Sequences affected: {summary['unique_sequences']}")
                print(f"   - High-risk mutations: {summary['high_risk']}")
                print(f"   - Medium-risk mutations: {summary['medium_risk']}")
                print(f"   - Segments affected: {summary['segments_affected']}")
                
                if summary['top_mutations']:
                    print("🔝 Most common mutations:")
                    for mut, count in list(summary['top_mutations'].items())[:3]:
                        print(f"   - {mut}: {count} times")
            else:
                print("ℹ️  No critical mutations detected in the analyzed sequences")
                print("   This could mean:")
                print("   - The sequences are from low-risk variants")
                print("   - Segment detection needs improvement")
                print("   - Reference sequences need updating")
        else:
            print(f"⚠️  Could not find test sequences at {fasta_file}")
            print("   Please run the NCBI downloader first to generate test data")
        
        print("\n🎉 Mutation detection test completed!")
        print("\nNext steps:")
        print("1. Analyze more comprehensive sequence datasets")
        print("2. Build the interactive surveillance dashboard")
        print("3. Set up automated mutation monitoring")
        
    except Exception as e:
        print(f"❌ Test failed: {e}")
        import traceback
        traceback.print_exc()


if __name__ == "__main__":
    test_mutation_detector()
