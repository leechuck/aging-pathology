@GrabResolver(name='central-apache', root='https://repo.maven.apache.org/maven2/')
@Grab('net.sourceforge.owlapi:org.semanticweb.hermit:1.4.3.517')
@Grab('net.sourceforge.owlapi:owlapi-distribution:5.1.7')
import org.semanticweb.owlapi.apibinding.OWLManager
import org.semanticweb.HermiT.ReasonerFactory
import org.semanticweb.owlapi.reasoner.InferenceType
import org.semanticweb.owlapi.profiles.OWL2DLProfile
import groovy.json.JsonOutput

def root=new File(args[0]);def o=new File(root,'code/results/reanalysis');def manager=OWLManager.createOWLOntologyManager();def ont=manager.loadOntologyFromOntologyDocument(new File(root,'review/upstream/PAMT.owl'));def profile=new OWL2DLProfile().checkOntology(ont)
new File(o,'owl_profile.txt').text=profile.toString()
def r=new ReasonerFactory().createReasoner(ont);def consistent=r.isConsistent();println("consistent ${consistent}");if(consistent)r.precomputeInferences(InferenceType.CLASS_HIERARCHY)
new File(o,'owl_reasoner.json').text=JsonOutput.prettyPrint(JsonOutput.toJson([source:'historical PAMT.owl; distinct from unavailable PAMTv2.owl',reasoner:r.reasonerName,version:r.reasonerVersion.toString(),owl2dl:profile.isInProfile(),consistent:consistent,unsatisfiable:consistent?r.getUnsatisfiableClasses().getEntitiesMinusBottom().collect{it.getIRI().toString()}:[]]))
if(consistent)new File(o,'owl_inferred.tsv').withWriter{w->w.println('child\tparent');ont.classesInSignature.each{c->r.getSuperClasses(c,false).flattened.each{p->w.println(c.getIRI().toString()+'\t'+p.getIRI().toString())};r.getEquivalentClasses(c).entities.findAll{it!=c}.each{p->w.println(c.getIRI().toString()+'\t'+p.getIRI().toString())}}}
r.dispose()
